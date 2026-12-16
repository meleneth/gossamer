require "gossamer"

RSpec.describe Gossamer::SurfaceContact do
  def triangle
    Gossamer::Mesh.new(vertices: [[-1,0,0],[1,0,0],[0,0,2]],triangles: [[0,2,1]])
  end

  it "samples shared edges once and includes the face centroid" do
    samples=described_class.compile(triangle,2)
    expect(samples.group_by(&:kind).transform_values(&:size)).to eq(vertex: 3,edge: 3,face: 1)
    face=samples.find { |s| s.kind==:face }
    expect(face.point(triangle.vertices)).to eq([0.0,0.0,2.0/3])
  end

  it "identifies a collision missed by all three vertices" do
    sphere=Gossamer::Collision::Sphere.new(center: [0,-0.1,0],radius: 0.3)
    s=Gossamer.simulation(mesh: triangle,colliders: [sphere],surface_resolution: 2)
    expect(s.diagnostics[:max_penetration]).to eq(0.0)
    expect(s.diagnostics[:contacts][:edge][:max_penetration]).to be_within(1e-9).of(0.202)
    expect(s.diagnostics[:max_sample_penetration]).to be > 0
    s.relax(8)
    expect(s.diagnostics[:max_sample_penetration]).to be < 1e-6
  end

  it "detects penetration strictly inside a face and supports vertex-only comparison" do
    collider=Gossamer::Collision::Sphere.new(center: [0,-0.1,2.0/3],radius: 0.2)
    a=Gossamer.simulation(mesh: triangle,colliders: [collider],surface_resolution: 1)
    b=Gossamer.simulation(mesh: triangle,colliders: [collider],surface_resolution: 2)
    expect(a.diagnostics[:max_sample_penetration]).to eq(0.0)
    expect(b.diagnostics[:contacts][:edge][:max_penetration]).to eq(0.0)
    expect(b.diagnostics[:contacts][:face][:max_penetration]).to be > 0.1
    b.relax(8)
    expect(b.diagnostics[:max_sample_penetration]).to be < 1e-6
  end

  it "distributes correction by barycentric effective inverse mass and respects pins" do
    sample=described_class.new([0,1],[0.25,0.75],:edge)
    points=[[0,-1,0],[1,-1,0]]
    sample.project(points,[0.0,1.0],Gossamer::Collision::Plane.new,0.0)
    expect(points.first).to eq([0,-1,0])
    expect(sample.point(points)[1]).to be_within(1e-12).of(0)
  end

  it "caps tangential friction by normal displacement" do
    sample=described_class.new([0],[1.0],:vertex)
    points=[[1.0,-0.2,0.0]]
    sample.project(points,[1.0],Gossamer::Collision::Plane.new,0.0,
      previous: [[0.0,0.0,0.0]],friction: 0.5)
    expect(points[0][0]).to be_within(1e-12).of(0.9)
    expect(points[0][1]).to eq(0.0)
  end

  it "leaves fully pinned contact samples immovable and reports them" do
    mesh=triangle
    s=Gossamer.simulation(mesh: mesh,pins: mesh.vertices.each_with_index.to_h { |p,i| [i,p] },
      colliders: [Gossamer::Collision::Sphere.new(center: [0,-0.1,0],radius: 0.3)])
    expect(s.relax.positions).to eq(mesh.vertices)
    expect(s.diagnostics[:contacts][:edge][:immovable_penetrating]).to eq(1)
  end
end
