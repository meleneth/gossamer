# frozen_string_literal: true
module Gossamer
  # Signed angle around the shared edge a->b. The first triangle is
  # oriented (a,b,c) and the second (b,a,d), independent of input winding.
  class Dihedral
    attr_reader :indices,:rest,:compliance
    def kind = :bend
    def initialize(indices:,points:,compliance:,rest_angle: nil)
      @indices=indices.dup.freeze
      @compliance=compliance
      @rest=geometry(points)&.first
      raise ArgumentError,"degenerate rest hinge" unless @rest
      @rest=self.class.wrap(Vector.number(rest_angle)) unless rest_angle.nil?
      reset
    end
    def reset = @lambda=0.0
    def self.wrap(angle) = Math.atan2(Math.sin(angle),Math.cos(angle))

    # Analytic gradient, in radians/metre. Signed angle avoids the
    # unsigned acos singularity at flat cloth. A collapsed current
    # triangle has no defined normal, and is explicitly reported.
    def geometry(points)
      a,b,c,d=indices.map { |i| points.fetch(i) }
      e=Vector.sub(b,a)
      ac,ad=Vector.sub(c,a),Vector.sub(d,a)
      e2=Vector.norm2(e)
      return if e2<=1e-24
      length=Math.sqrt(e2)
      n1=Vector.cross(e,ac)
      n2=Vector.cross(ad,e)
      n12,n22=Vector.norm2(n1),Vector.norm2(n2)
      return if n12<=1e-24 || n22<=1e-24
      axis=Vector.mul(e,1.0/length)
      angle=Math.atan2(Vector.dot(axis,Vector.cross(n1,n2)),Vector.dot(n1,n2))
      gc=Vector.mul(n1,-length/n12)
      gd=Vector.mul(n2,-length/n22)
      tc,td=Vector.dot(ac,e)/e2,Vector.dot(ad,e)/e2
      gb=Vector.add(Vector.mul(gc,-tc),Vector.mul(gd,-td))
      ga=Vector.add(Vector.mul(gc,tc-1),Vector.mul(gd,td-1))
      [angle,[ga,gb,gc,gd]]
    end

    def project(points,weights,dt)
      value=geometry(points)
      return unless value
      angle,gradients=value
      denominator=indices.zip(gradients).sum { |i,g| weights[i]*Vector.norm2(g) }
      return if denominator<=1e-24
      alpha=compliance/(dt*dt)
      dl=(-self.class.wrap(angle-rest)-alpha*@lambda)/(denominator+alpha)
      @lambda+=dl
      indices.zip(gradients).each do |i,g|
        next if weights[i].zero?
        points[i]=Vector.add(points[i],Vector.mul(g,weights[i]*dl))
      end
    end
    def error(points)
      value=geometry(points)
      value && self.class.wrap(value.first-rest).abs
    end
  end
end
