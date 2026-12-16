# frozen_string_literal: true
module Gossamer
  # Discrete two-sided vertex/triangle proximity. A fresh sweep-and-prune
  # broad phase is built per iteration. Local topological neighbours and
  # seam-equivalent neighbours are excluded. No crossing history or CCD.
  class SelfContact
    attr_reader :thickness

    def initialize(mesh:,thickness:,seams: [])
      @mesh=mesh
      @thickness=Vector.number(thickness,min: 1e-9)
      parent=Array.new(mesh.vertices.size) { |i| i }
      root=->(i) { i=parent[i] while parent[i]!=i; i }
      seams.each do |a,b|
        ra,rb=root.call(a),root.call(b)
        parent[[ra,rb].max]=[ra,rb].min
      end
      groups=parent.each_index.map { |i| root.call(i) }
      neighbours=Hash.new { |h,k| h[k]={k=>true} }
      mesh.edges.each do |a,b|
        x,y=groups[a],groups[b]
        neighbours[x][y]=true
        neighbours[y][x]=true
      end
      @excluded=groups.map { |g| neighbours[g].freeze }.freeze
      @face_groups=mesh.triangles.map { |f| f.map { |i| groups[i] }.freeze }.freeze
      freeze
    end

    def candidates(points)
      boxes=@mesh.triangles.each_with_index.map do |face,id|
        bounds=face.map { |i| points[i] }.transpose.map(&:minmax)
        [bounds[0][0]-thickness,bounds[0][1]+thickness,id,bounds]
      end.sort_by { |lo,_,id,_| [lo,id] }
      active=[]
      cursor=0
      result=[]
      points.each_index.sort_by { |i| [points[i][0],i] }.each do |i|
        x,y,z=points[i]
        while cursor<boxes.size && boxes[cursor][0]<=x
          active << boxes[cursor]
          cursor+=1
        end
        active.reject! { |_,hi,_,_| hi<x }
        active.each do |_,_,id,bounds|
          next unless y.between?(bounds[1][0]-thickness,bounds[1][1]+thickness) &&
            z.between?(bounds[2][0]-thickness,bounds[2][1]+thickness)
          next if @face_groups[id].any? { |g| @excluded[i].key?(g) }
          result << [i,id]
        end
      end
      result.sort
    end

    # Closest point barycentrics and outward separation direction. At exact
    # coincidence use deterministic face normal (winding sets tie direction).
    def contact(points,i,id)
      face=@mesh.triangles[id]
      a,b,c=face.map { |j| points[j] }
      ab,ac=Vector.sub(b,a),Vector.sub(c,a)
      normal=Vector.cross(ab,ac)
      return if Vector.norm2(normal)<=1e-24
      q=Vector.closest_triangle(points[i],a,b,c)
      delta=Vector.sub(points[i],q)
      length=Vector.norm(delta)
      return if length>=thickness
      aq=Vector.sub(q,a)
      d00,d01,d11=Vector.dot(ab,ab),Vector.dot(ab,ac),Vector.dot(ac,ac)
      d20,d21=Vector.dot(aq,ab),Vector.dot(aq,ac)
      denom=Vector.norm2(normal)
      v=((d11*d20-d01*d21)/denom).clamp(0.0,1.0)
      w=((d00*d21-d01*d20)/denom).clamp(0.0,1.0-v)
      [face,[1-v-w,v,w],length>1e-12 ? Vector.mul(delta,1.0/length) : Vector.unit(normal),thickness-length]
    end

    def project(points,weights)
      candidates(points).each do |i,id|
        hit=contact(points,i,id)
        next unless hit
        face,bary,normal,depth=hit
        ids=[i,*face]
        gradients=[1.0,*bary.map { |v| -v }]
        denom=ids.zip(gradients).sum { |j,g| weights[j]*g*g }
        next if denom.zero?
        ids.zip(gradients).each do |j,g|
          next if weights[j].zero?
          points[j]=Vector.add(points[j],Vector.mul(normal,depth*weights[j]*g/denom))
        end
      end
    end

    def diagnostics(points,weights)
      pairs=candidates(points)
      hits=pairs.filter_map do |i,id|
        hit=contact(points,i,id)
        next unless hit
        face,bary,_,depth=hit
        immovable=weights[i].zero? && face.zip(bary).all? { |j,b| weights[j].zero? || b.zero? }
        [depth,immovable]
      end
      {candidates: pairs.size,contacts: hits.count { |d,_| d>1e-8 },
       max_penetration: hits.map(&:first).max || 0.0,
       immovable_contacts: hits.count { |d,m| d>1e-8 && m }}
    end
  end
end
