# frozen_string_literal: true
require "digest"
require "json"

module Gossamer
  # Single independent cloth surface; immutable rest geometry and stable
  # ordering. No rendering, callbacks, clock or random state.
  class Simulation
    attr_reader :rest_mesh,:timestep,:iterations,:tick,:clearance,:particle_masses

    def initialize(mesh:,positions: nil,pins: {},colliders: [],timestep: 1.0/120,
                   iterations: 16,gravity: [0,-9.81,0],mass: 1.0,
                   stretch_compliance: 0.0,bend_compliance: 0.001,
                   shear_edges: [],shear_compliance: 0.0,clearance: 0.002,damping: 0.02,
                   surface_resolution: 2,friction: 0.0,bend_model: :dihedral,
                   continuous: false,sweep_tolerance: 1e-5,sweep_queries: 64,
                   fabric: nil,areal_density: nil,seams: [],seam_compliance: 0.0,
                   seam_hinges: [],seam_bend_compliance: 0.001,self_collision: nil,trace_iterations: 0,seam_mode: :constraint,
                   fabric_solver: :xpbd,static_gravity: false,coupled_bending: false,static_friction: false)
      unless trace_iterations.is_a?(Integer) && trace_iterations.between?(0,64)
        raise ArgumentError,"trace_iterations must be 0..64"
      end
      unless %i[xpbd energy].include?(fabric_solver)
        raise ArgumentError,"invalid fabric solver"
      end
      unless [static_gravity,coupled_bending,static_friction].all? { |v| [true,false].include?(v) }
        raise ArgumentError,"invalid static energy option"
      end
      if (static_gravity || coupled_bending || static_friction) && fabric_solver!=:energy
        raise ArgumentError,"static energy options require energy fabric solver"
      end
      @static_gravity,@coupled_bending,@static_friction=static_gravity,coupled_bending,static_friction
      @fabric_report=nil
      @trace_limit=trace_iterations
      @trace=[]
      @traced_iterations=0
      @rest_mesh=mesh
      @timestep=Vector.number(timestep,min: 1e-6,max: 1.0)
      raise ArgumentError, "invalid iterations" unless iterations.is_a?(Integer) && iterations.between?(1,1024)
      @iterations=iterations
      @gravity=Vector.point(gravity).freeze
      @mass=Vector.number(mass,min: 1e-9)
      @clearance=Vector.number(clearance,min: 0)
      @damping=Vector.number(damping,min: 0,max: 1)
      @friction=Vector.number(friction,min: 0)
      @contacts=SurfaceContact.compile(mesh,surface_resolution)
      @surface_order=(@contacts.reject { |s| s.kind==:vertex }+@contacts.select { |s| s.kind==:vertex }).freeze
      raise ArgumentError,"invalid continuous option" unless [true,false].include?(continuous)
      @continuous=continuous
      @sweep_tolerance=Vector.number(sweep_tolerance,min: 1e-12)
      raise ArgumentError,"invalid sweep query budget" unless sweep_queries.is_a?(Integer) && sweep_queries.between?(2,4096)
      @sweep_queries=sweep_queries
      @sweep_counts={}
      raise ArgumentError,"invalid bending model" unless %i[dihedral distance].include?(bend_model)
      @positions=validated_points(positions || mesh.vertices)
      @pins=pins.to_h do |i,p|
        validate_index(i)
        [i,Vector.point(p).freeze]
      end.sort.to_h.freeze
      @particle_masses=if areal_density.nil?
        Array.new(mesh.vertices.size,@mass).freeze
      else
        density=Vector.number(areal_density,min: 1e-9)
        masses=Array.new(mesh.vertices.size,0.0)
        mesh.triangles.each do |ids|
          a,b,c=ids.map { |i| mesh.vertices.fetch(i) }
          share=density*Vector.norm(Vector.cross(Vector.sub(b,a),Vector.sub(c,a)))/6.0
          ids.each { |i| masses[i]+=share }
        end
        raise ArgumentError,"unreferenced or zero mass vertex" unless masses.all? { |m| m.finite? && m>0 && (1.0/m).finite? }
        masses.freeze
      end
      @weights=particle_masses.map { |m| 1.0/m }
      @pins.each { |i,p| @weights[i]=0.0; @positions[i]=p.dup }
      @weights.freeze
      @representatives=(0...mesh.vertices.size).to_a.freeze
      @colliders=colliders.dup.freeze
      unless @colliders.all? { |c| c.respond_to?(:contact) }
        raise ArgumentError, "invalid collider"
      end
      stretch=Vector.number(stretch_compliance,min: 0)
      shear=Vector.number(shear_compliance,min: 0)
      bend=bend_compliance.nil? ? nil : Vector.number(bend_compliance,min: 0)
      unless fabric.nil? || fabric.is_a?(Fabric)
        raise ArgumentError,"invalid fabric"
      end
      # Fabric strain replaces edge stretch, rather than fighting a second
      # independent isotropic constraint system on the same triangles.
      @constraints=fabric ? fabric.constraints(mesh) : mesh.edges.map { |a,b| distance(a,b,stretch,:stretch) }
      # The triangulation edges already constrain in-plane lengths.
      # Optional extra shear links are independently authored.
      extra=shear_edges.map do |a,b|
        validate_index(a);validate_index(b)
        raise ArgumentError, "identical shear endpoints" if a==b
        [a,b].sort
      end.uniq.sort-mesh.edges
      @constraints.concat(extra.map { |a,b| distance(a,b,shear,:shear) })
      compliance=Vector.number(seam_compliance,min: 0)
      pairs=seams.map do |pair|
        raise ArgumentError,"invalid seam pair" unless pair.is_a?(Array) && pair.size==2
        a,b=pair
        validate_index(a);validate_index(b)
        raise ArgumentError,"identical seam endpoints" if a==b
        [a,b].sort
      end.uniq.sort
      unless %i[constraint welded].include?(seam_mode)
        raise ArgumentError,"invalid seam mode"
      end
      if seam_mode==:welded
        raise ArgumentError,"welded seams must have zero compliance" unless compliance.zero?
        @weld=WeldedPoints.new(points: @positions,masses: particle_masses,pairs: pairs,pins: @pins)
        mesh.triangles.each { |ids| validate_distinct_dofs(ids) }
        extra.each { |ids| validate_distinct_dofs(ids) }
        @positions=@weld
        @weights=@weld.weights
        @representatives=@weld.representatives
      end
      @constraints.concat(pairs.map { |a,b| Seam.new(a: a,b: b,compliance: compliance) })
      if bend
        hinges=mesh.edge_faces.filter_map do |edge,ids|
          raise ArgumentError,"nonmanifold cloth hinge" if ids.size>2
          next unless ids.size==2
          c,d=ids.map { |id| (mesh.triangles[id]-edge).first }
          next if c==d
          edge+[c,d]
        end
        hinges.each { |ids| validate_distinct_dofs(ids) } if @weld
        if bend_model==:dihedral
          @constraints.concat(hinges.map { |ids| Dihedral.new(indices: ids,points: mesh.vertices,compliance: bend) })
        else
          links=hinges.map { |ids| ids.last(2).sort }.uniq.sort
          @constraints.concat(links.map { |a,b| distance(a,b,bend,:bend) })
        end
      end
      @constraints.concat(SeamHinge.compile(mesh,pairs,seam_hinges,@positions,
        Vector.number(seam_bend_compliance,min: 0)))
      if @weld
        @constraints.grep(SeamHinge).each do |h|
          a,b,_,_,e,f=h.indices
          validate_distinct_dofs([a,b,e,f])
        end
      end
      @self_contact=SelfContact.new(mesh: mesh,thickness: self_collision,seams: pairs) unless self_collision.nil?
      @constraints.freeze
      if fabric_solver==:energy
        if @coupled_bending && bend_model!=:dihedral
          raise ArgumentError,"coupled energy requires angular bending"
        end
        if @static_gravity && @pins.empty? && @colliders.empty?
          raise ArgumentError,"gravity relaxation needs an attachment or collider"
        end
        angles=@coupled_bending ? @constraints.select { |c| c.is_a?(Dihedral) || c.is_a?(SeamHinge) } : []
        @fabric_descent=FabricDescent.new(@constraints.grep(Strain),bending: angles,
          masses: @static_gravity ? particle_masses : nil,gravity: @static_gravity ? @gravity : [0,0,0])
      end
      @stages=@constraints.chunk { |c| c.is_a?(Strain) ? :fabric : c.kind }.map { |kind,cs| [kind,cs.freeze].freeze }.freeze
      @velocities=Array.new(mesh.vertices.size) { [0.0,0.0,0.0] }
      @tick=0
    end

    def positions = @positions.map { |p| p.dup.freeze }.freeze
    def mesh = rest_mesh.with_vertices(@positions)

    def step(count=1)
      raise ArgumentError, "invalid step count" unless count.is_a?(Integer) && count>=0
      raise ArgumentError,"energy fabric solver supports static relaxation only" if @fabric_descent && count>0
      count.times { advance(dynamic: true) }
      self
    end

    # Quasistatic constraint relaxation. Optional gravity potential, no inertia. Fixed
    # passes are deliberate: diagnostics expose residual rather than
    # implicitly claiming that convergence was achieved.
    def relax(count=1)
      raise ArgumentError, "invalid pass count" unless count.is_a?(Integer) && count>=0
      count.times { advance(dynamic: false) }
      self
    end

    # Detached diagnostic snapshots; tracing never changes projection order.
    def stage_trace = Marshal.load(Marshal.dump(@trace))

    def diagnostics
      errors=@constraints.group_by(&:kind).transform_values do |cs|
        values=cs.map { |c| c.error(@positions) }
        unit=case cs.first
        when Dihedral, SeamHinge then :radians
        when Strain then :dimensionless
        else :metres
        end
        result={max_error: values.compact.max,undefined: values.count(nil),unit: unit}
        valid=values.each_index.select { |i| !values[i].nil? }
        result[:count]=values.size
        unless valid.empty?
          worst=valid.max_by { |i| values[i] }
          constraint=cs[worst]
          ids=constraint.respond_to?(:indices) ? constraint.indices : [constraint.a,constraint.b]
          result[:worst_vertices]=ids.dup
          result[:rms_error]=Math.sqrt(valid.sum { |i| values[i]**2 }.fdiv(valid.size))
        end
        if cs.first.is_a?(Distance)
          result[:max_relative_error]=cs.zip(values).filter_map { |c,v| v/c.rest if v }.max
        end
        result
      end
      by_kind=@contacts.group_by(&:kind).transform_values do |samples|
        depths=samples.map { |s| s.penetration(@positions,@colliders,clearance) }
        {samples: samples.size,max_penetration: depths.max || 0.0,
         penetrating: depths.count { |v| v>1e-8 },
         immovable_penetrating: samples.zip(depths).count { |s,d| d>1e-8 && !s.movable?(@weights) }}
      end
      vertex=by_kind.fetch(:vertex)
      {tick: tick, constraints: errors, max_penetration: vertex.fetch(:max_penetration),
       penetrating_vertices: vertex.fetch(:penetrating),
       pinned_penetrating_vertices: vertex.fetch(:immovable_penetrating),
       max_sample_penetration: by_kind.values.map { |v| v.fetch(:max_penetration) }.max,
       contacts: by_kind,sweep: @sweep_counts.dup,
       self_collision: @self_contact&.diagnostics(@positions,@weights),
       mass_kg: particle_masses.sum,
       fabric_energy: @fabric_descent && {value: @fabric_descent.energy(@positions),last_projection: @fabric_report},
       objective_energy: @fabric_descent && (@static_gravity || @coupled_bending) ? @fabric_descent.components(@positions) : nil}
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
      if @weld
        @weld.validate_state!(points,speeds)
        points=@weld.restore_positions(points)
      end
      @positions,@velocities,@tick=points,speeds,tick
      @sweep_counts={}
      @fabric_report=nil
      @trace=[]
      @traced_iterations=0
      self
    end

    private

    def validate_distinct_dofs(ids)
      unless ids.map { |i| @weld.representative(i) }.uniq.size==ids.size
        raise ArgumentError,"weld collapses a mechanical constraint"
      end
    end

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
      data=[rest_mesh.vertices,rest_mesh.triangles]
      data << @weld.mapping if @weld
      Digest::SHA256.hexdigest(JSON.generate(data))
    end

    def sweep_from(previous)
      @surface_order.each do |sample|
        next unless sample.movable?(@weights)
        @colliders.each do |collider|
          result=sample.sweep(@positions,@weights,collider,previous,clearance,
            tolerance: @sweep_tolerance,max_queries: @sweep_queries)
          @sweep_counts[result.status]=@sweep_counts.fetch(result.status,0)+1
        end
      end
    end

    def trace_stage(stage,previous,iteration)
      movement=@positions.each_index.map { |i| Vector.norm(Vector.sub(@positions[i],previous[i])) }
      worst=movement.each_index.max_by { |i| movement[i] }
      @trace << {tick: tick,iteration: iteration,stage: stage,
        max_displacement: movement[worst],worst_moved_vertex: worst,
        diagnostics: diagnostics}
      @positions.map(&:dup)
    end

    def advance(dynamic:)
      old=@positions.map(&:dup)
      @sweep_counts={}
      if dynamic
        @representatives.each do |i|
          next if @weights[i].zero?
          v=Vector.add(Vector.mul(@velocities[i],1.0-@damping),Vector.mul(@gravity,timestep))
          @positions[i]=Vector.add(@positions[i],Vector.mul(v,timestep))
        end
      end
      sweep_from(old) if @continuous && dynamic
      @constraints.each(&:reset)
      iterations.times do |iteration|
        tracing=@traced_iterations<@trace_limit
        previous=@positions.map(&:dup) if tracing
        previous=trace_stage(:start,previous,iteration) if tracing
        before=@positions.map(&:dup) if @continuous && dynamic && !@colliders.empty?
        friction_origin=@positions.map(&:dup) if @static_friction && !dynamic && !@colliders.empty?
        @stages.each do |kind,constraints|
          # Exact sewn points are already identical throughout every
          # projection. Keep seam residuals but never project them again.
          if kind==:fabric && @fabric_descent
            @fabric_report=@fabric_descent.project(@positions,@weights)
          elsif !(@weld && kind==:seam) && !(@coupled_bending && %i[bend seam_bend].include?(kind))
            constraints.each { |c| c.project(@positions,@weights,timestep) }
          end
          previous=trace_stage(kind,previous,iteration) if tracing
        end
        @self_contact&.project(@positions,@weights)
        previous=trace_stage(:self_contact,previous,iteration) if tracing && @self_contact
        sweep_from(before) if before
        previous=trace_stage(:sweep,previous,iteration) if tracing && before
        unless @colliders.empty?
          # Finish with vertices so surface corrections do not silently
          # leave a vertex inside the last collider in a single-body solve.
          @surface_order.each do |sample|
            @colliders.each do |collider|
              sample.project(@positions,@weights,collider,clearance,
                previous: dynamic ? old : friction_origin,friction: @friction)
            end
          end
          previous=trace_stage(:body_contact,previous,iteration) if tracing
        end
        @traced_iterations+=1 if tracing
      end
      raise FloatDomainError, "nonfinite solved positions" unless @positions.all? { |p| p.all?(&:finite?) }
      @velocities=@positions.each_index.map do |i|
        dynamic && @weights[i]>0 ? Vector.mul(Vector.sub(@positions[i],old[i]),1.0/timestep) : [0.0,0.0,0.0]
      end
      @tick+=1
    end
  end
end
