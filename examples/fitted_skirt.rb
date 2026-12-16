# frozen_string_literal: true
require "gossamer"
require "fileutils"
require "json"

# Two shaped flat panels, wrapped into an initial cylindrical assembly.
# These are illustrative dimensions, not a human sizing standard.
pattern=Gossamer::Pattern.define do
  refine 3
  outline={
    hem_left: [-0.30,-0.48],hem_right: [0.30,-0.48],
    hip_right: [0.35,-0.16],waist_right: [0.25,0],
    waist_left: [-0.25,0],hip_left: [-0.35,-0.16]
  }
  %i[front back].each_with_index do |name,index|
    panel name,outline: outline,grain: Math::PI/4 do
      edge :left,:hem_left,:hip_left,:waist_left
      edge :right,:hem_right,:hip_right,:waist_right
      edge :waist,:waist_left,:waist_right
      place do |x,y|
        width=if y>=-0.16
          0.25-y*0.10/0.16
        else
          0.35+(y+0.16)*0.05/0.32
        end
        theta=index*Math::PI+Math::PI*(x+width)/(2*width)
        radius=width*2/Math::PI
        [radius*Math.cos(theta),y,radius*Math.sin(theta)]
      end
    end
    attach name,:waist
  end
  sew :right,[:front,:right],[:back,:left]
  sew :left,[:back,:right],[:front,:left]
end

fabric=pattern.fabric(warp_compliance: 1e-8,weft_compliance: 3e-8,shear_compliance: 1e-6)
body=Gossamer::Collision::Capsule.new(a: [0,-0.37,0],b: [0,0.05,0],radius: 0.145)
solver=pattern.simulation(fabric: fabric,areal_density: 0.14,
  colliders: [body],clearance: 0.003,bend_compliance: 0.002,
  self_collision: 0.002,iterations: 16)
FileUtils.mkdir_p("build")
File.write("build/skirt-flat.obj",pattern.mesh.obj)
File.write("build/skirt-initial.obj",pattern.mesh.with_vertices(pattern.positions).obj)
solver.relax(12)
File.write("build/skirt-fitted.obj",solver.mesh.obj)
puts JSON.pretty_generate(solver.diagnostics)
