# frozen_string_literal: true
require "gossamer"
require "fileutils"
require "json"
n=17
vertices=n.times.flat_map do |z|
  n.times.map { |x| [(x-(n-1)/2.0)*0.075,0.8,(z-(n-1)/2.0)*0.075] }
end
triangles=(n-1).times.flat_map do |z|
  (n-1).times.flat_map do |x|
    a=z*n+x
    [[a,a+n,a+1],[a+1,a+n,a+n+1]]
  end
end
cloth=Gossamer::Mesh.new(vertices: vertices,triangles: triangles)
sphere=Gossamer::Collision::Sphere.new(center: [0,0,0],radius: 0.45)
floor=Gossamer::Collision::Plane.new(offset: -0.65)
solver=Gossamer.simulation(mesh: cloth,colliders: [sphere,floor],
  stretch_compliance: 1e-7,bend_compliance: 0.005)
FileUtils.mkdir_p("build")
File.write("build/rest.obj",cloth.obj)
solver.step(240)
File.write("build/draped.obj",solver.mesh.obj)
puts JSON.pretty_generate(solver.diagnostics)
