# frozen_string_literal: true
module Gossamer
  # Owned immutable triangle topology. Positions are in metres.
  class Mesh
    attr_reader :vertices, :triangles, :edges, :edge_faces

    def initialize(vertices:, triangles:)
      @vertices=vertices.map { |p| Vector.point(p).freeze }.freeze
      raise ArgumentError, "empty mesh" if @vertices.empty? || triangles.empty?
      seen={}
      @triangles=triangles.map do |face|
        unless face.is_a?(Array) && face.size==3 && face.uniq.size==3 &&
          face.all? { |i| i.is_a?(Integer) && i.between?(0,@vertices.size-1) }
          raise ArgumentError, "invalid triangle"
        end
        key=face.sort
        raise ArgumentError, "duplicate triangle" if seen[key]
        seen[key]=true
        a,b,c=face.map { |i| @vertices.fetch(i) }
        raise ArgumentError, "degenerate triangle" if Vector.norm2(Vector.cross(Vector.sub(b,a),Vector.sub(c,a)))<=1e-24
        face.dup.freeze
      end.freeze
      adjacency={}
      @triangles.each_with_index do |f,index|
        f.zip(f.rotate).each { |a,b| (adjacency[[a,b].sort] ||= []) << index }
      end
      @edges=adjacency.keys.sort.map(&:freeze).freeze
      @edge_faces=@edges.to_h { |e| [e,adjacency.fetch(e).freeze] }.freeze
      freeze
    end

    def with_vertices(points)
      raise ArgumentError, "vertex count mismatch" unless points.size==vertices.size
      self.class.new(vertices: points,triangles: triangles)
    end

    # Explicit triangulation for polygon meshes, with caller responsible for
    # supplying convex planar faces or a correct pre-triangulation.
    def self.from_polygons(vertices:, polygons:)
      new(vertices: vertices,triangles: polygons.flat_map do |f|
        raise ArgumentError, "invalid polygon" if f.size<3
        (1...f.size-1).map { |i| [f[0],f[i],f[i+1]] }
      end)
    end

    def obj
      vertices.map { |p| "v #{p.join(' ')}" }.concat(
        triangles.map { |f| "f #{f.map { |i| i+1 }.join(' ')}" }
      ).join("\n")+"\n"
    end
  end
end
