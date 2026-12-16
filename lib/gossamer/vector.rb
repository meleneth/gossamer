# frozen_string_literal: true
module Gossamer
  module Vector
    module_function

    def point(value)
      raise ArgumentError, "expected a 3-vector" unless value.is_a?(Array) && value.size == 3
      value.map { |v| number(v) }
    end

    def number(v, min: nil, max: nil)
      raise ArgumentError, "expected finite numeric value" unless v.is_a?(Numeric) && v.real? && v.finite?
      x = v.to_f
      raise ArgumentError, "value outside bounds" unless x.finite? && (!min || x >= min) && (!max || x <= max)
      x
    end

    def add(a,b) = [a[0]+b[0],a[1]+b[1],a[2]+b[2]]
    def sub(a,b) = [a[0]-b[0],a[1]-b[1],a[2]-b[2]]
    def mul(a,s) = [a[0]*s,a[1]*s,a[2]*s]
    def dot(a,b) = a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
    def cross(a,b) = [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
    def norm2(a) = dot(a,a)
    def norm(a) = Math.sqrt(norm2(a))
    def unit(a)
      length = norm(a)
      raise ArgumentError, "zero length vector" unless length > 1e-12
      mul(a,1.0/length)
    end

    def closest_segment(p,a,b)
      ab=sub(b,a)
      t=(dot(sub(p,a),ab)/norm2(ab)).clamp(0.0,1.0)
      add(a,mul(ab,t))
    end

    # Closest point via Voronoi regions of a nondegenerate triangle.
    def closest_triangle(p,a,b,c)
      ab,ac=sub(b,a),sub(c,a)
      ap=sub(p,a)
      d1,d2=dot(ab,ap),dot(ac,ap)
      return a if d1<=0 && d2<=0
      bp=sub(p,b)
      d3,d4=dot(ab,bp),dot(ac,bp)
      return b if d3>=0 && d4<=d3
      vc=d1*d4-d3*d2
      return add(a,mul(ab,d1/(d1-d3))) if vc<=0 && d1>=0 && d3<=0
      cp=sub(p,c)
      d5,d6=dot(ab,cp),dot(ac,cp)
      return c if d6>=0 && d5<=d6
      vb=d5*d2-d1*d6
      return add(a,mul(ac,d2/(d2-d6))) if vb<=0 && d2>=0 && d6<=0
      va=d3*d6-d5*d4
      return add(b,mul(sub(c,b),(d4-d3)/((d4-d3)+(d5-d6)))) if va<=0 && d4-d3>=0 && d5-d6>=0
      inv=1.0/(va+vb+vc)
      add(a,add(mul(ab,vb*inv),mul(ac,vc*inv)))
    end
  end
end
