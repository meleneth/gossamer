# frozen_string_literal: true
module Gossamer
  # A virtual shared edge consists of the averages of paired seam endpoints.
  # The angular gradient is mapped back to the six actual panel vertices.
  class SeamHinge
    attr_reader :indices,:rest,:compliance
    def kind = :seam_bend

    def initialize(indices:,points:,compliance:,rest_angle:)
      @indices=indices.dup.freeze
      @compliance=compliance
      @hinge=Dihedral.new(indices: [0,1,2,3],points: virtual(points),
        compliance: compliance,rest_angle: rest_angle)
      @rest=@hinge.rest
      reset
    end

    def reset = @lambda=0.0

    def virtual(points)
      a,b,c,d,e,f=indices.map { |i| points.fetch(i) }
      [Vector.mul(Vector.add(a,c),0.5),Vector.mul(Vector.add(b,d),0.5),e,f]
    end

    def geometry(points)
      result=@hinge.geometry(virtual(points))
      return unless result
      angle,(a,b,c,d)=result
      [angle,[Vector.mul(a,0.5),Vector.mul(b,0.5),
        Vector.mul(a,0.5),Vector.mul(b,0.5),c,d]]
    end

    def project(points,weights,dt)
      value=geometry(points)
      return unless value
      angle,gradients=value
      terms=indices.zip(gradients)
      if points.respond_to?(:representative)
        # Chain rule: sum gradients sharing a physical degree of freedom
        # BEFORE computing the effective mass denominator.
        combined={}
        terms.each do |i,g|
          r=points.representative(i)
          combined[r]=combined.key?(r) ? Vector.add(combined[r],g) : g
        end
        terms=combined.to_a
      end
      denom=terms.sum { |i,g| weights[i]*Vector.norm2(g) }
      return if denom<=1e-24
      alpha=compliance/(dt*dt)
      dl=(-Dihedral.wrap(angle-rest)-alpha*@lambda)/(denom+alpha)
      @lambda+=dl
      terms.each do |i,g|
        next if weights[i].zero?
        points[i]=Vector.add(points[i],Vector.mul(g,weights[i]*dl))
      end
    end

    def error(points)
      value=geometry(points)
      value && Dihedral.wrap(value.first-rest).abs
    end

    # Explicitly authored edge pairs, rather than guessing seam orientation.
    # Each entry is [[a,b],[c,d],angle_in_radians]; a is sewn to c, b to d.
    def self.compile(mesh,pairs,definitions,points,compliance)
      used={}
      definitions.map do |entry|
        unless entry.is_a?(Array) && entry.size==3 && entry.first(2).all? { |e| e.is_a?(Array) && e.size==2 }
          raise ArgumentError,"invalid seam hinge definition"
        end
        left,right,angle=entry
        a,b=left
        c,d=right
        unless (left+right).all? { |i| i.is_a?(Integer) && i.between?(0,mesh.vertices.size-1) } &&
          (left+right).uniq.size==4 && pairs.include?([a,c].sort) && pairs.include?([b,d].sort)
          raise ArgumentError,"seam hinge requires paired distinct endpoints"
        end
        faces=[left,right].map do |edge|
          key=edge.sort
          raise ArgumentError,"duplicate seam hinge edge" if used[key]
          used[key]=true
          ids=mesh.edge_faces.fetch(key,[])
          raise ArgumentError,"seam hinge requires boundary edges" unless ids.size==1
          (mesh.triangles[ids.first]-edge).first
        end
        ids=[a,b,c,d,*faces]
        raise ArgumentError,"seam hinge requires six distinct vertices" unless ids.uniq.size==6
        new(indices: ids,points: points,compliance: compliance,rest_angle: angle)
      end.sort_by(&:indices)
    end
  end
end
