# frozen_string_literal: true
module Gossamer
  # Conservative traversal of a straight material-point trajectory through
  # a static signed-distance field. An exact signed distance is 1-Lipschitz.
  # Endpoint distance sums certify whole intervals; otherwise bisect in
  # temporal order. Exhaustion blocks at the last certified prefix.
  module Sweep
    Result=Data.define(:fraction,:status,:queries)
    module_function

    def trace(collider,from,to,clearance:,tolerance: 1e-6,max_queries: 64)
      tolerance=Vector.number(tolerance,min: 1e-12)
      clearance=Vector.number(clearance,min: 0)
      raise ArgumentError,"invalid query budget" unless max_queries.is_a?(Integer) && max_queries>=2
      delta=Vector.sub(to,from)
      length=Vector.norm(delta)
      return Result.new(1.0,:clear,0) if length<=1e-12
      queries=0
      distance=->(t) do
        queries+=1
        collider.contact(Vector.add(from,Vector.mul(delta,t))).distance-clearance+tolerance
      end
      a,b=distance.call(0.0),distance.call(1.0)
      return Result.new(0.0,:initial_overlap,queries) if a<0
      # Left-first DFS: process a prefix before any later interval.
      stack=[[0.0,1.0,a,b]]
      safe=0.0
      until stack.empty?
        lo,hi,dl,dh=stack.pop
        span=(hi-lo)*length
        if dl>=0 && dh>=0 && (dl+dh>=span || dl>=span)
          safe=hi
          next
        end
        if span<=tolerance
          return Result.new(safe,dh<0 ? :hit : :uncertain,queries)
        end
        return Result.new(safe,:budget,queries) if queries>=max_queries
        mid=(lo+hi)*0.5
        dm=distance.call(mid)
        stack << [mid,hi,dm,dh] << [lo,mid,dl,dm]
      end
      Result.new(1.0,:clear,queries)
    end
  end
end
