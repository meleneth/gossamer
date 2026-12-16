require "gossamer"

RSpec.describe Gossamer::Collision do
  it "reports signed distances and outward normals for primitives" do
    sphere=described_class::Sphere.new(center: [0,0,0],radius: 1)
    expect(sphere.contact([0.5,0,0]).distance).to eq(-0.5)
    expect(sphere.contact([0.5,0,0]).normal).to eq([1.0,0.0,0.0])
    capsule=described_class::Capsule.new(a: [0,-1,0],b: [0,1,0],radius: 0.5)
    expect(capsule.contact([0.25,0,0]).distance).to eq(-0.25)
    expect(capsule.contact([0,2,0]).distance).to eq(0.5)
  end

  def tetrahedron
    Gossamer::Mesh.new(vertices: [[0,0,0],[1,0,0],[0,1,0],[0,0,1]],
      triangles: [[0,2,1],[0,1,3],[0,3,2],[1,2,3]])
  end

  it "detects interior, face and vertex contacts on a closed triangle mesh" do
    c=described_class::TriangleMesh.new(mesh: tetrahedron)
    expect(c.contact([0.1,0.2,0.2]).distance).to be_within(1e-9).of(-0.1)
    expect(c.contact([0.1,0.2,0.2]).normal[0]).to be_within(1e-9).of(-1)
    expect(c.contact([-0.1,0.2,0.2]).distance).to be_within(1e-9).of(0.1)
    expect(c.contact([0,0.2,0.2]).distance).to eq(0.0)
    expect(c.contact([-1,-1,-1]).distance).to be_within(1e-9).of(Math.sqrt(3))
  end

  it "rejects open and reversed collider meshes" do
    mesh=tetrahedron
    open=Gossamer::Mesh.new(vertices: mesh.vertices,triangles: mesh.triangles.take(3))
    reversed=Gossamer::Mesh.new(vertices: mesh.vertices,triangles: mesh.triangles.map(&:reverse))
    expect { described_class::TriangleMesh.new(mesh: open) }.to raise_error(ArgumentError)
    expect { described_class::TriangleMesh.new(mesh: reversed) }.to raise_error(ArgumentError)
  end
end
