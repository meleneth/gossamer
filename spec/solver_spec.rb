require "gossamer"

RSpec.describe Gossamer do
  def patch(y=1.0)
    Gossamer::Mesh.new(vertices: [[-0.5,y,-0.5],[0.5,y,-0.5],[0.5,y,0.5],[-0.5,y,0.5]],
      triangles: [[0,2,1],[0,3,2]])
  end

  it "keeps the rest mesh immutable and solves a stretched pinned edge" do
    mesh=patch
    positions=mesh.vertices.map(&:dup)
    positions[1][0]+=0.4
    s=Gossamer.simulation(mesh: mesh,positions: positions,pins: {0=>mesh.vertices[0]},bend_compliance: nil)
    before=s.diagnostics[:constraints][:stretch][:max_error]
    s.relax(8)
    expect(s.diagnostics[:constraints][:stretch][:max_error]).to be < before*0.01
    expect(s.positions[0]).to eq(mesh.vertices[0])
    expect(mesh.vertices[1][0]).to eq(0.5)
    expect(s.mesh.triangles).to eq(mesh.triangles)
  end

  it "falls and settles above a plane with specified clearance" do
    s=Gossamer.simulation(mesh: patch,colliders: [Gossamer::Collision::Plane.new],clearance: 0.01)
    s.step(240)
    expect(s.positions.all? { |p| p[1]>=0.01-1e-9 }).to be true
    expect(s.positions.map { |p| p[1] }.max).to be_within(1e-6).of(0.01)
    expect(s.diagnostics[:max_penetration]).to be < 1e-9
  end

  it "replays exactly after a JSON snapshot roundtrip" do
    opts={mesh: patch,pins: {0=>[-0.5,1,-0.5]},colliders: [Gossamer::Collision::Plane.new]}
    a=Gossamer.simulation(**opts).step(12)
    b=Gossamer.simulation(**opts).restore(JSON.parse(JSON.generate(a.snapshot)))
    expect(a.step(20).snapshot).to eq(b.step(20).snapshot)
  end

  it "reports a pinned point that cannot be moved out of collision" do
    mesh=patch(-0.1)
    s=Gossamer.simulation(mesh: mesh,pins: {0=>mesh.vertices[0]},colliders: [Gossamer::Collision::Plane.new])
    s.relax
    expect(s.diagnostics[:pinned_penetrating_vertices]).to eq(1)
    expect(s.diagnostics[:max_penetration]).to be_within(1e-9).of(0.102)
  end

  it "uses compliant XPBD rather than an always rigid projection" do
    a=patch
    p=a.vertices.map { |x,y,z| [x*1.5,y,z*1.5] }
    rigid=Gossamer.simulation(mesh: a,positions: p,bend_compliance: nil).relax
    soft=Gossamer.simulation(mesh: a,positions: p,stretch_compliance: 0.1,bend_compliance: nil).relax
    expect(soft.diagnostics[:constraints][:stretch][:max_error]).to be > rigid.diagnostics[:constraints][:stretch][:max_error]
  end

  it "rejects invalid topology and snapshots" do
    expect { Gossamer::Mesh.new(vertices: [[0,0,0]],triangles: [[0,0,0]]) }.to raise_error(ArgumentError)
    s=Gossamer.simulation(mesh: patch)
    expect { s.restore(s.snapshot.merge("topology"=>"invalid")) }.to raise_error(ArgumentError)
    expect { s.step(-1) }.to raise_error(ArgumentError)
  end
end
