# frozen_string_literal: true
module Gossamer
  # A material point on a cloth triangle or edge. Barycentric weights
  # remain fixed in rest topology; contact corrections are distributed
  # by the chain rule, not by moving the entire triangle rigidly.
  class SurfaceContact
    attr_reader :indices,:coefficients,:kind

    def initialize(indices,coefficients,kind)
      @indices=indices.dup.freeze
      @coefficients=coefficients.dup.freeze
      @kind=kind
      freeze
    end

    # Unique vertex and edge samples, then triangle interiors. Resolution 1
    # deliberately retains the legacy vertex-only mode. Resolution >=2
    # always includes each face centroid as well as the triangular lattice.
    def self.compile(mesh,resolution)
      unless resolution.is_a?(Integer) && resolution.between?(1,16)
        raise ArgumentError,"invalid surface resolution"
      end
      samples=mesh.vertices.each_index.map { |i| new([i],[1.0],:vertex) }
      return samples.freeze if resolution==1
      mesh.edges.each do |a,b|
        (1...resolution).each do |i|
          t=i.fdiv(resolution)
          samples << new([a,b],[1-t,t],:edge)
        end
      end
      mesh.triangles.each do |face|
        (1...resolution).each do |a|
          (1...(resolution-a)).each do |b|
            c=resolution-a-b
            samples << new(face,[a.fdiv(resolution),b.fdiv(resolution),c.fdiv(resolution)],:face)
          end
        end
        samples << new(face,[1.0/3,1.0/3,1.0/3],:face) unless resolution%3==0
      end
      samples.freeze
    end

    def point(points)
      return points.fetch(indices.first) if kind==:vertex
      value=[0.0,0.0,0.0]
      indices.zip(coefficients).each do |i,b|
        p=points.fetch(i)
        3.times { |axis| value[axis]+=p[axis]*b }
      end
      value
    end

    def movable?(weights) = indices.any? { |i| weights[i]>0 }

    def penetration(points,colliders,clearance)
      p=point(points)
      colliders.map { |c| [clearance-c.contact(p).distance,0.0].max }.max || 0.0
    end

    # Roll back this material point to its certified trajectory prefix.
    # The same barycentric effective mass used for contact distributes
    # the correction. Subsequent constraints can still move other samples.
    def sweep(points,weights,collider,previous,clearance,tolerance:,max_queries:)
      from,to=point(previous),point(points)
      result=Sweep.trace(collider,from,to,clearance: clearance,tolerance: tolerance,max_queries: max_queries)
      if result.fraction<1 && result.status!=:initial_overlap
        correction=Vector.mul(Vector.sub(from,to),1-result.fraction)
        distribute(points,weights,correction)
      end
      result
    end

    # Hard unilateral constraint C = signed_distance(p) - clearance >= 0.
    # Effective inverse mass is sum(w_i * b_i^2). Coulomb-style positional
    # friction caps tangential correction by mu times normal correction.
    # Only dynamic steps apply friction; static fitting has no velocity.
    def project(points,weights,collider,clearance,previous: nil,friction: 0.0)
      denominator=indices.zip(coefficients).sum { |i,b| weights[i]*b*b }
      return if denominator.zero?
      p=point(points)
      contact=collider.contact(p)
      depth=clearance-contact.distance
      return unless depth>0
      normal_delta=Vector.mul(contact.normal,depth)
      correction=normal_delta
      if previous && friction>0
        motion=Vector.sub(p,point(previous))
        tangent=Vector.sub(motion,Vector.mul(contact.normal,Vector.dot(motion,contact.normal)))
        length=Vector.norm(tangent)
        if length>1e-12
          correction=Vector.sub(correction,Vector.mul(tangent,[1.0,friction*depth/length].min))
        end
      end
      distribute(points,weights,correction,denominator)
    end

    private

    def distribute(points,weights,correction,denominator=nil)
      denominator ||= indices.zip(coefficients).sum { |i,b| weights[i]*b*b }
      return if denominator.zero?
      indices.zip(coefficients).each do |i,b|
        next if weights[i].zero?
        points[i]=Vector.add(points[i],Vector.mul(correction,weights[i]*b/denominator))
      end
    end
  end
end
