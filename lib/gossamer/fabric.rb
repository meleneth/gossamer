# frozen_string_literal: true
module Gossamer
  # Per-vertex material coordinates (warp, weft) in a consistent chart.
  # Duplicated vertices allow different charts on sewn panels.
  class Fabric
    attr_reader :uv,:warp_compliance,:weft_compliance,:shear_compliance

    def initialize(uv:,warp_compliance:,weft_compliance:,shear_compliance:)
      @uv=uv.map do |p|
        raise ArgumentError,"expected two material coordinates" unless p.is_a?(Array) && p.size==2
        p.map { |v| Vector.number(v) }.freeze
      end.freeze
      @warp_compliance=Vector.number(warp_compliance,min: 0)
      @weft_compliance=Vector.number(weft_compliance,min: 0)
      @shear_compliance=Vector.number(shear_compliance,min: 0)
      freeze
    end

    def constraints(mesh)
      raise ArgumentError,"material coordinate count mismatch" unless uv.size==mesh.vertices.size
      mesh.triangles.flat_map do |ids|
        a,b,c=ids.map { |i| uv.fetch(i) }
        u1,v1=b.zip(a).map { |x,y| x-y }
        u2,v2=c.zip(a).map { |x,y| x-y }
        det=u1*v2-u2*v1
        raise ArgumentError,"degenerate material triangle" unless det.abs>1e-14
        u=[(v1-v2)/det,v2/det,-v1/det]
        v=[(u2-u1)/det,-u2/det,u1/det]
        # Normalize each rest tangent independently. Rest angle need not
        # be orthogonal, and non-flat rest geometry is supported.
        u=normalize_tangent(ids,u,mesh.vertices)
        v=normalize_tangent(ids,v,mesh.vertices)
        p,q,r=ids.map { |i| mesh.vertices.fetch(i) }
        area=Vector.norm(Vector.cross(Vector.sub(q,p),Vector.sub(r,p)))*0.5
        {warp: warp_compliance,weft: weft_compliance,fabric_shear: shear_compliance}.map do |kind,compliance|
          Strain.new(indices: ids,u: u,v: v,kind: kind,points: mesh.vertices,compliance: compliance/area)
        end
      end
    end

    private

    def normalize_tangent(ids,coefficients,points)
      length=Vector.norm(Strain.tangent(ids,coefficients,points))
      raise ArgumentError,"degenerate material tangent" unless length>1e-12
      coefficients.map { |x| x/length }.freeze
    end
  end

  # Dimensionless Green strain components: half squared tangent lengths
  # (warp/weft), and tangent dot product (engineering shear). Each scalar
  # is a separate XPBD constraint, with independently authored compliance.
  class Strain
    attr_reader :indices,:kind,:rest,:compliance

    def self.tangent(ids,coefficients,points)
      # Relative differences avoid cancellation under global translations.
      origin=points.fetch(ids.first)
      ids.zip(coefficients).drop(1).reduce([0.0,0.0,0.0]) do |sum,(i,b)|
        Vector.add(sum,Vector.mul(Vector.sub(points.fetch(i),origin),b))
      end
    end

    def initialize(indices:,u:,v:,kind:,points:,compliance:)
      @indices=indices.dup.freeze
      @u,@v=u,v
      @kind,@compliance=kind,compliance
      @rest=geometry(points).first
      reset
    end

    def reset = @lambda=0.0

    def geometry(points)
      a=self.class.tangent(indices,@u,points)
      b=self.class.tangent(indices,@v,points)
      case kind
      when :warp
        [Vector.norm2(a)*0.5,@u.map { |c| Vector.mul(a,c) }]
      when :weft
        [Vector.norm2(b)*0.5,@v.map { |c| Vector.mul(b,c) }]
      when :fabric_shear
        [Vector.dot(a,b),@u.zip(@v).map { |u,v| Vector.add(Vector.mul(b,u),Vector.mul(a,v)) }]
      else
        raise ArgumentError,"invalid strain kind"
      end
    end

    def project(points,weights,dt)
      value,gradients=geometry(points)
      denominator=indices.zip(gradients).sum { |i,g| weights[i]*Vector.norm2(g) }
      return if denominator<=1e-24
      alpha=compliance/(dt*dt)
      dl=(-(value-rest)-alpha*@lambda)/(denominator+alpha)
      @lambda+=dl
      indices.zip(gradients).each do |i,g|
        next if weights[i].zero?
        points[i]=Vector.add(points[i],Vector.mul(g,weights[i]*dl))
      end
    end

    def error(points) = (geometry(points).first-rest).abs
  end
end
