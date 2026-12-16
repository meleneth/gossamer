require "gossamer"

RSpec.describe Gossamer::Sweep do
  let(:sphere) { Gossamer::Collision::Sphere.new(center: [0,0,0],radius: 0.5) }

  it "blocks a trajectory that crosses a sphere with both endpoints outside" do
    r=described_class.trace(sphere,[-2,0,0],[2,0,0],clearance: 0.01)
    expect(r.status).not_to eq(:clear)
    expect(r.fraction).to be_within(1e-5).of((2-0.51)/4)
  end

  it "certifies a near miss without blocking motion" do
    r=described_class.trace(sphere,[-2,0.6,0],[2,0.6,0],clearance: 0.01)
    expect(r.status).to eq(:clear)
    expect(r.fraction).to eq(1.0)
  end

  it "fails closed on budget exhaustion and reports initial overlap separately" do
    r=described_class.trace(sphere,[-2,0,0],[2,0,0],clearance: 0,max_queries: 2)
    expect([r.status,r.fraction]).to eq([:budget,0.0])
    r=described_class.trace(sphere,[0,0,0],[2,0,0],clearance: 0)
    expect(r.status).to eq(:initial_overlap)
  end

  it "detects fast motion through a static triangle collider" do
    mesh=Gossamer::Mesh.new(vertices: [[0,0,0],[1,0,0],[0,1,0],[0,0,1]],
      triangles: [[0,2,1],[0,1,3],[0,3,2],[1,2,3]])
    body=Gossamer::Collision::TriangleMesh.new(mesh: mesh)
    r=described_class.trace(body,[-1,0.2,0.2],[2,0.2,0.2],clearance: 0.01)
    expect(r.fraction).to be_within(1e-5).of(0.99/3)
    expect(r.status).not_to eq(:clear)
  end

  it "prevents a fast cloth patch from tunneling on the prediction step" do
    mesh=Gossamer::Mesh.new(vertices: [[-2,-0.05,0],[-2,0.05,0],[-2,0,0.05]],triangles: [[0,1,2]])
    opts={mesh: mesh,colliders: [sphere],gravity: [0,0,0],timestep: 1.0,
      damping: 0,clearance: 0.01,surface_resolution: 1,bend_compliance: nil}
    discrete=Gossamer.simulation(**opts)
    swept=Gossamer.simulation(**opts,continuous: true)
    snapshot=discrete.snapshot.merge("velocities"=>Array.new(3) { [4,0,0] })
    discrete.restore(snapshot).step
    swept.restore(snapshot).step
    expect(discrete.positions.all? { |p| p[0]>1 }).to be true
    expect(swept.positions.all? { |p| p[0]<-0.49 }).to be true
    expect(swept.diagnostics[:sweep].keys-[:clear]).not_to be_empty
  end
end
