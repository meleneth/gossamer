# frozen_string_literal: true
require "digest"
require "json"

module Gossamer
  # Single independent cloth surface; immutable rest geometry and stable
  # ordering. No rendering, callbacks, clock or random state.
  class Simulation
    attr_reader :rest_mesh,:timestep,:iterations,:tick,:clearance

    def initialize(mesh:,positions: nil,pins: {},colliders: [],timestep: 1.0/120,
                   iterations: 16,gravity: [0,-9.81,0],mass: 1.0,
                   stretch_compliance: 0.0,bend_compliance: 0.001,
                   shear_edges: [],shear_compliance: 0.0,clearance: 0.002,damping: 0.02)
      @rest_mesh=mesh
      @timestep=Vector.number(timestep,min: 1e-6,max: 1.0)
      raise ArgumentError, "invalid iterations" unless iterations.is_a?(Integer) && iterations.between?(1,1024)
      @iterations=iterations
      @gravity=Vector.point(gravity).freeze
      @mass=Vector.number(mass,min: 1e-9)
      @clearance=Vector.number(clearance,min: 0)
      @damping=Vector.number(damping,min: 0,max: 1)
      @positions=validated_points(positions || mesh.vertices)
      @pins=pins.to_h do |i,p|
        validate_index(i)
        [i,Vector.point(p).freeze]
      end.sort.to_h.freeze
      @weights=Array.new(mesh.vertices.size,1.0/@mass)
      @pins.each { |i,p| @weights[i]=0.0; @positions[i]=p.dup }
      @weights.freeze
      @colliders=colliders.dup.freeze
      unless @colliders.all? { |c| c.respond_to?(:contact) }
        raise ArgumentError, "invalid collider"
      end
      stretch=Vector.number(stretch_compliance,min: 0)
      shear=Vector.number(shear_compliance,min: 0)
      bend=bend_compliance.nil? ? nil : Vector.number(bend_compliance,min: 0)
      @constraints=mesh.edges.map { |a,b| distance(a,b,stretch,:stretch) }
      # The triangulation edges already constrain in-plane lengths.
      # Optional extra shear links are independently authored.
      extra=shear_edges.map do |a,b|
        validate_index(a);validate_index(b)
        raise ArgumentError, "identical shear endpoints" if a==b
        [a,b].sort
      end.uniq.sort-mesh.edges
      @constraints.concat(extra.map { |a,b| distance(a,b,shear,:shear) })
      if bend
        links=mesh.edge_faces.filter_map do |edge,ids|
          next unless ids.size==2
          a,b=ids.map { |id| (mesh.triangles[id]-edge).first }
          next if a==b
          [a,b].sort
        end.uniq.sort
        # Opposite-vertex distance is a bending surrogate, not a physical
        # dihedral-angle or curvature constraint.
        @constraints.concat(links.map { |a,b| distance(a,b,bend,:bend) })
      end
      @constraints.freeze
      @velocities=Array.new(mesh.vertices.size) { [0.0,0.0,0.0] }
      @tick=0
    end

    def positions = @positions.map { |p| p.dup.freeze }.freeze
    def mesh = rest_mesh.with_vertices(@positions)

    def step(count=1)
      raise ArgumentError, "invalid step count" unless count.is_a?(Integer) && count>=0
      count.times { advance(dynamic: true) }
      self
    end

    # Quasistatic constraint relaxation. No gravity or inertia. Fixed
    # passes are deliberate: diagnostics expose residual rather than
    # implicitly claiming that convergence was achieved.
    def relax(count=1)
      raise ArgumentError, "invalid pass count" unless count.is_a?(Integer) && count>=0
      count.times { advance(dynamic: false) }
      self
    end

    def diagnostics
      errors=@constraints.group_by(&:kind).transform_values do |cs|
        {max_error: cs.map { |c| c.error(@positions) }.max,
         max_relative_error: cs.map { |c| c.error(@positions)/c.rest }.max}
      end
      penetrations=@positions.map do |p|
        @colliders.map { |c| [clearance-c.contact(p).distance,0.0].max }.max || 0.0
      end
      {tick: tick, constraints: errors, max_penetration: penetrations.max,
       penetrating_vertices: penetrations.count { |v| v>1e-8 },
       pinned_penetrating_vertices: @pins.keys.count { |i| penetrations[i]>1e-8 }}
    end

    # Restore state into an identically configured simulation. Colliders
    # and constraints are configuration, not serialized executable objects.
    def snapshot
      {"schema"=>1,"tick"=>tick,"positions"=>positions,
       "velocities"=>@velocities.map { |p| p.dup.freeze }.freeze,
       "topology"=>topology_id}
    end

    def restore(snapshot)
      unless snapshot.fetch("schema")==1 && snapshot.fetch("topology")==topology_id
        raise ArgumentError, "incompatible snapshot"
      end
      tick=snapshot.fetch("tick")
      raise ArgumentError, "invalid tick" unless tick.is_a?(Integer) && tick>=0
      points=validated_points(snapshot.fetch("positions"))
      speeds=validated_points(snapshot.fetch("velocities"))
      @pins.each do |i,p|
        raise ArgumentError, "snapshot violates pin" unless points[i]==p && speeds[i].all?(&:zero?)
      end
      @positions,@velocities,@tick=points,speeds,tick
      self
    end

    private

    def validate_index(i)
      raise ArgumentError, "invalid vertex index" unless i.is_a?(Integer) && i.between?(0,rest_mesh.vertices.size-1)
    end

    def validated_points(points)
      raise ArgumentError, "vertex count mismatch" unless points.size==rest_mesh.vertices.size
      points.map { |p| Vector.point(p) }
    end

    def distance(a,b,compliance,kind)
      rest=Vector.norm(Vector.sub(rest_mesh.vertices[b],rest_mesh.vertices[a]))
      raise ArgumentError, "zero rest distance" unless rest>1e-12
      Distance.new(a: a,b: b,rest: rest,compliance: compliance,kind: kind)
    end

    def topology_id
      Digest::SHA256.hexdigest(JSON.generate([rest_mesh.vertices,rest_mesh.triangles]))
    end

    def advance(dynamic:)
      old=@positions.map(&:dup)
      if dynamic
        @positions.each_index do |i|
          next if @weights[i].zero?
          v=Vector.add(Vector.mul(@velocities[i],1.0-@damping),Vector.mul(@gravity,timestep))
          @positions[i]=Vector.add(@positions[i],Vector.mul(v,timestep))
        end
      end
      @constraints.each(&:reset)
      iterations.times do
        @constraints.each { |c| c.project(@positions,@weights,timestep) }
        @positions.each_index do |i|
          next if @weights[i].zero?
          @colliders.each do |collider|
            contact=collider.contact(@positions[i])
            depth=clearance-contact.distance
            @positions[i]=Vector.add(@positions[i],Vector.mul(contact.normal,depth)) if depth>0
          end
        end
      end
      raise FloatDomainError, "nonfinite solved positions" unless @positions.all? { |p| p.all?(&:finite?) }
      @velocities=@positions.each_index.map do |i|
        dynamic && @weights[i]>0 ? Vector.mul(Vector.sub(@positions[i],old[i]),1.0/timestep) : [0.0,0.0,0.0]
      end
      @tick+=1
    end
  end
end
