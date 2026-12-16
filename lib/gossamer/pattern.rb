# frozen_string_literal: true
module Gossamer
  # Trusted Ruby authoring DSL. Flat pattern geometry is independent of the
  # initial assembled shape. All dimensions are metres, grain is radians.
  module Pattern
    EPS=1e-12
    Panel=Data.define(:name,:outline,:edges,:grain,:origin,:u,:v,:placement)
    Sewing=Data.define(:name,:left,:right,:reverse,:angle)

    def self.define(&block)
      builder=Builder.new
      builder.instance_eval(&block)
      builder.compile
    end

    class PanelBuilder
      attr_reader :edges
      def initialize(outline)
        @outline=outline
        @edges={}
      end

      # A named boundary chain in either direction around the polygon.
      def edge(name,*corners)
        raise ArgumentError,"duplicate edge name" if edges.key?(name)
        keys=@outline.keys
        ids=corners.map { |k| keys.index(k) || raise(ArgumentError,"unknown outline corner") }
        unless ids.size>=2 && ids.uniq.size==ids.size &&
          [1,-1].any? { |direction| ids.each_cons(2).all? { |a,b| (a+direction)%keys.size==b } }
          raise ArgumentError,"edge must follow a contiguous boundary chain"
        end
        edges[name]=ids.freeze
      end

      # A trusted map from flat (x,y) coordinates to initial 3D positions.
      # This affects initial placement only, never rest lengths or grain.
      def place(&block)
        raise ArgumentError,"placement requires a block" unless block
        raise ArgumentError,"duplicate placement" if @placement
        @placement=block
      end
      attr_reader :placement
    end

    class Builder
      def initialize
        @panels={}
        @sewing={}
        @attachments=[]
        @refinement=0
      end

      def refine(level)
        unless level.is_a?(Integer) && level.between?(0,5)
          raise ArgumentError,"refinement must be 0..5"
        end
        @refinement=level
      end

      def panel(name,outline:,grain: 0.0,origin: [0,0,0],u: [1,0,0],v: [0,1,0],&block)
        raise ArgumentError,"duplicate panel" if @panels.key?(name)
        unless outline.is_a?(Hash) && outline.size>=3
          raise ArgumentError,"outline must be an ordered hash of named corners"
        end
        outline=outline.transform_values do |p|
          raise ArgumentError,"expected flat 2-vector" unless p.is_a?(Array) && p.size==2
          p.map { |x| Vector.number(x) }.freeze
        end.freeze
        u,v=Vector.point(u),Vector.point(v)
        unless (Vector.norm(u)-1).abs<=1e-9 && (Vector.norm(v)-1).abs<=1e-9 && Vector.dot(u,v).abs<=1e-9
          raise ArgumentError,"placement frame must be orthonormal"
        end
        builder=PanelBuilder.new(outline)
        builder.instance_eval(&block) if block
        @panels[name]=Panel.new(name,outline,builder.edges.freeze,Vector.number(grain),
          Vector.point(origin).freeze,u.freeze,v.freeze,builder.placement)
      end

      def sew(name,left,right,reverse: false,angle: nil)
        raise ArgumentError,"duplicate seam" if @sewing.key?(name)
        unless [left,right].all? { |r| r.is_a?(Array) && r.size==2 } && [true,false].include?(reverse)
          raise ArgumentError,"invalid seam reference"
        end
        @sewing[name]=Sewing.new(name,left.dup.freeze,right.dup.freeze,reverse,
          angle.nil? ? nil : Vector.number(angle))
      end

      def attach(panel,edge)
        @attachments << [panel,edge].freeze
      end

      def compile
        raise ArgumentError,"empty pattern" if @panels.empty?
        Compiler.new(@panels.values,@sewing.values,@attachments,@refinement).compile
      end
    end

    # Simple polygon ear clipping. No holes, collinear consecutive corners
    # or self-intersections. All output triangles are counterclockwise.
    module Polygon
      module_function
      def cross(a,b,c)
        (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
      end

      def on_segment?(a,b,p)
        cross(a,b,p).abs<=EPS && 2.times.all? { |i| p[i].between?([a[i],b[i]].min-EPS,[a[i],b[i]].max+EPS) }
      end

      def intersect?(a,b,c,d)
        x,y=cross(a,b,c),cross(a,b,d)
        z,w=cross(c,d,a),cross(c,d,b)
        return true if (x>EPS && y< -EPS || x< -EPS && y>EPS) &&
          (z>EPS && w< -EPS || z< -EPS && w>EPS)
        on_segment?(a,b,c) || on_segment?(a,b,d) || on_segment?(c,d,a) || on_segment?(c,d,b)
      end

      def triangulate(points)
        n=points.size
        raise ArgumentError,"repeated polygon corner" unless points.uniq.size==n
        n.times do |i|
          raise ArgumentError,"collinear consecutive corners" if cross(points[i-1],points[i],points[(i+1)%n]).abs<=EPS
          (i+1...n).each do |j|
            next if j==i+1 || (i==0 && j==n-1)
            if intersect?(points[i],points[(i+1)%n],points[j],points[(j+1)%n])
              raise ArgumentError,"self-intersecting polygon"
            end
          end
        end
        area=points.zip(points.rotate).sum { |a,b| a[0]*b[1]-a[1]*b[0] }
        raise ArgumentError,"zero area polygon" if area.abs<=EPS
        remaining=(0...n).to_a
        remaining.reverse! if area<0
        triangles=[]
        while remaining.size>3
          ear=remaining.each_index.find do |i|
            ids=[remaining[i-1],remaining[i],remaining[(i+1)%remaining.size]]
            a,b,c=ids.map { |j| points[j] }
            next false if cross(a,b,c)<=EPS
            (remaining-ids).none? do |j|
              p=points[j]
              cross(a,b,p)>=-EPS && cross(b,c,p)>=-EPS && cross(c,a,p)>=-EPS
            end
          end
          raise ArgumentError,"cannot triangulate polygon" unless ear
          triangles << [remaining[ear-1],remaining[ear],remaining[(ear+1)%remaining.size]]
          remaining.delete_at(ear)
        end
        raise ArgumentError,"degenerate final ear" if cross(*remaining.map { |i| points[i] })<=EPS
        triangles << remaining
      end

      # Conforming midpoint refinement with shared edge vertices. Every
      # boundary segment doubles its sample count at each level, preserving
      # explicit seam correspondence without hanging nodes.
      def refine(points,triangles,edges,levels)
        points=points.map(&:dup)
        levels.times do
          cache={}
          midpoint=->(a,b) do
            key=[a,b].sort
            cache[key] ||= begin
              p,q=points.values_at(a,b)
              points << [0.5*(p[0]+q[0]),0.5*(p[1]+q[1])]
              points.size-1
            end
          end
          triangles=triangles.flat_map do |a,b,c|
            ab,bc,ca=midpoint.call(a,b),midpoint.call(b,c),midpoint.call(c,a)
            [[a,ab,ca],[ab,b,bc],[ca,bc,c],[ab,bc,ca]]
          end
          edges=edges.transform_values do |chain|
            chain.each_cons(2).flat_map { |a,b| [a,midpoint.call(a,b)] }+[chain.last]
          end
        end
        [points,triangles,edges]
      end
    end

    class Assembly
      attr_reader :mesh,:positions,:uv,:panels,:edges,:seams,:seam_hinges,:pins,:seam_names

      def initialize(mesh:,positions:,uv:,panels:,edges:,seams:,seam_hinges:,pins:,seam_names:)
        @mesh,@positions,@uv=mesh,positions.freeze,uv.freeze
        @panels,@edges=panels.freeze,edges.freeze
        @seams,@seam_hinges=seams.freeze,seam_hinges.freeze
        @pins,@seam_names=pins.freeze,seam_names.freeze
        freeze
      end

      def fabric(warp_compliance:,weft_compliance:,shear_compliance:)
        Fabric.new(uv: uv,warp_compliance: warp_compliance,
          weft_compliance: weft_compliance,shear_compliance: shear_compliance)
      end

      def simulation(**options)
        reserved=%i[mesh positions pins seams seam_hinges]
        raise ArgumentError,"assembly owns topology and initial attachments" unless (reserved & options.keys).empty?
        Simulation.new(**options,mesh: mesh,positions: positions,pins: pins,seams: seams,seam_hinges: seam_hinges)
      end
    end

    class Compiler
      def initialize(panels,sewing,attachments,refinement)
        @panels,@sewing,@attachments,@refinement=panels,sewing,attachments,refinement
      end

      def compile
        rest,positions,uv,triangles=[],[],[],[]
        panels,edges={},{}
        @panels.each do |panel|
          outline=panel.outline.values
          flat,faces,chains=Polygon.refine(outline,Polygon.triangulate(outline),panel.edges,@refinement)
          offset=rest.size
          panels[panel.name]=(offset...(offset+flat.size)).freeze
          c,s=Math.cos(panel.grain),Math.sin(panel.grain)
          flat.each do |x,y|
            rest << [x,y,0.0]
            uv << [x*c+y*s,-x*s+y*c].freeze
            point=if panel.placement
              panel.placement.call(x,y)
            else
              Vector.add(panel.origin,Vector.add(Vector.mul(panel.u,x),Vector.mul(panel.v,y)))
            end
            positions << Vector.point(point).freeze
          end
          triangles.concat(faces.map { |face| face.map { |i| i+offset } })
          chains.each { |name,chain| edges[[panel.name,name].freeze]=chain.map { |i| i+offset }.freeze }
        end
        mesh=Mesh.new(vertices: rest,triangles: triangles)
        # Reject collapsed assembly triangles before entering the solver.
        mesh.with_vertices(positions)
        seams,hinges,names=[],[],{}
        used={}
        @sewing.each do |seam|
          a,b=[seam.left,seam.right].map { |r| edges.fetch(r) { raise ArgumentError,"unknown seam edge" } }
          b=b.reverse if seam.reverse
          raise ArgumentError,"seam sample counts differ" unless a.size==b.size
          raise ArgumentError,"seam must join distinct vertices" unless (a & b).empty?
          [a,b].each do |chain|
            chain.each_cons(2) do |i,j|
              key=[i,j].sort
              raise ArgumentError,"boundary segment sewn more than once" if used[key]
              used[key]=true
            end
          end
          pairs=a.zip(b).map(&:freeze).freeze
          names[seam.name]=pairs
          seams.concat(pairs)
          unless seam.angle.nil?
            a.each_cons(2).zip(b.each_cons(2)).each do |left,right|
              hinges << [left.freeze,right.freeze,seam.angle].freeze
            end
          end
        end
        pins={}
        @attachments.each do |ref|
          edges.fetch(ref) { raise ArgumentError,"unknown attachment edge" }.each { |i| pins[i]=positions[i] }
        end
        Assembly.new(mesh: mesh,positions: positions,uv: uv,panels: panels,edges: edges,
          seams: seams.map { |a,b| [a,b].sort.freeze }.uniq.sort,
          seam_hinges: hinges,pins: pins.sort.to_h,seam_names: names)
      end
    end
  end
end
