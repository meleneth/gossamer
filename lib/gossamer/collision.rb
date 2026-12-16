# frozen_string_literal: true
module Gossamer
  module Collision
    # Positive distance outside; unit normal toward free space.
    Contact=Data.define(:distance,:normal)

    class Plane
      def initialize(normal: [0,1,0],offset: 0)
        @normal=Vector.unit(Vector.point(normal)).freeze
        @offset=Vector.number(offset)
        freeze
      end
      def contact(p) = Contact.new(Vector.dot(p,@normal)-@offset,@normal)
    end

    class Sphere
      def initialize(center:,radius:)
        @center=Vector.point(center).freeze
        @radius=Vector.number(radius,min: 1e-9)
        freeze
      end
      def contact(p)
        d=Vector.sub(p,@center)
        length=Vector.norm(d)
        Contact.new(length-@radius,length>1e-12 ? Vector.mul(d,1.0/length) : [0.0,1.0,0.0])
      end
    end

    class Capsule
      def initialize(a:,b:,radius:)
        @a,@b=Vector.point(a).freeze,Vector.point(b).freeze
        @radius=Vector.number(radius,min: 1e-9)
        @axis=Vector.unit(Vector.sub(@b,@a)).freeze
        axis=@axis[0].abs<0.9 ? [1,0,0] : [0,1,0]
        @fallback=Vector.unit(Vector.cross(@axis,axis)).freeze
        freeze
      end
      def contact(p)
        d=Vector.sub(p,Vector.closest_segment(p,@a,@b))
        length=Vector.norm(d)
        Contact.new(length-@radius,length>1e-12 ? Vector.mul(d,1.0/length) : @fallback)
      end
    end

    # Static triangle collider. BVH accelerates closest-point queries.
    # Angle-weighted pseudonormals classify interior for a consistently
    # outward-oriented, closed, non-self-intersecting manifold.
    class TriangleMesh
      Node=Data.define(:lo,:hi,:left,:right,:ids)
      def initialize(mesh:)
        @mesh=mesh
        @normals=[]
        @vertex_normals=Array.new(mesh.vertices.size) { [0.0,0.0,0.0] }
        @edge_normals={}
        directed=Hash.new(0)
        mesh.triangles.each do |f|
          a,b,c=f.map { |i| mesh.vertices.fetch(i) }
          n=Vector.unit(Vector.cross(Vector.sub(b,a),Vector.sub(c,a))).freeze
          @normals << n
          f.each_with_index do |i,k|
            j,l=f[(k+1)%3],f[(k+2)%3]
            directed[[i,j]]+=1
            u=Vector.unit(Vector.sub(mesh.vertices[j],mesh.vertices[i]))
            v=Vector.unit(Vector.sub(mesh.vertices[l],mesh.vertices[i]))
            angle=Math.acos(Vector.dot(u,v).clamp(-1.0,1.0))
            @vertex_normals[i]=Vector.add(@vertex_normals[i],Vector.mul(n,angle))
            edge=[i,j].sort
            @edge_normals[edge]=Vector.add(@edge_normals.fetch(edge,[0.0,0.0,0.0]),n)
          end
        end
        unless mesh.edges.all? { |a,b| directed[[a,b]]==1 && directed[[b,a]]==1 }
          raise ArgumentError, "collider must be closed and consistently oriented"
        end
        # Reject globally reversed winding. This does not validate that
        # every disconnected component is outward or free of intersections.
        volume=mesh.triangles.sum do |f|
          a,b,c=f.map { |i| mesh.vertices[i] }
          Vector.dot(a,Vector.cross(b,c))/6.0
        end
        raise ArgumentError, "collider must have positive signed volume" unless volume>0
        @normals.freeze
        @vertex_normals.each(&:freeze).freeze
        @edge_normals.transform_values!(&:freeze).freeze
        @root=build((0...mesh.triangles.size).to_a)
        freeze
      end

      def contact(p)
        best=nearest(@root,p,nil)
        d2,id,q=best
        n=pseudonormal(id,q)
        delta=Vector.sub(p,q)
        length=Math.sqrt(d2)
        return Contact.new(0.0,Vector.unit(n)) if length<=1e-12
        sign=Vector.dot(delta,n)<0 ? -1.0 : 1.0
        Contact.new(sign*length,Vector.mul(delta,sign/length))
      end

      private

      def build(ids)
        points=ids.flat_map { |i| @mesh.triangles[i].map { |j| @mesh.vertices[j] } }
        lo,hi=points.transpose.map(&:minmax).transpose.map(&:freeze)
        return Node.new(lo,hi,nil,nil,ids.freeze) if ids.size<=8
        axis=(0...3).max_by { |i| hi[i]-lo[i] }
        ordered=ids.sort_by { |i| [@mesh.triangles[i].sum { |j| @mesh.vertices[j][axis] },i] }
        mid=ordered.size/2
        Node.new(lo,hi,build(ordered.take(mid)),build(ordered.drop(mid)),nil)
      end

      def bound(node,p)
        3.times.sum { |i| [node.lo[i]-p[i],p[i]-node.hi[i],0.0].max**2 }
      end

      def nearest(node,p,best)
        return best if best && bound(node,p)>best[0]
        if node.ids
          node.ids.each do |id|
            a,b,c=@mesh.triangles[id].map { |i| @mesh.vertices[i] }
            q=Vector.closest_triangle(p,a,b,c)
            d2=Vector.norm2(Vector.sub(p,q))
            best=[d2,id,q] if !best || d2<best[0] || (d2==best[0] && id<best[1])
          end
        else
          [node.left,node.right].sort_by { |child| bound(child,p) }.each do |child|
            best=nearest(child,p,best)
          end
        end
        best
      end

      def pseudonormal(id,q)
        face=@mesh.triangles[id]
        vertex=face.find { |i| Vector.norm2(Vector.sub(q,@mesh.vertices[i]))<=1e-20 }
        n=if vertex
          @vertex_normals[vertex]
        else
          edge=face.zip(face.rotate).find do |a,b|
            Vector.norm2(Vector.sub(q,Vector.closest_segment(q,@mesh.vertices[a],@mesh.vertices[b])))<=1e-20
          end
          edge ? @edge_normals.fetch(edge.sort) : @normals[id]
        end
        Vector.norm2(n)>1e-20 ? n : @normals[id]
      end
    end
  end
end
