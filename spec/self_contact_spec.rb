require "gossamer"

RSpec.describe Gossamer::SelfContact do
  def mesh
    Gossamer::Mesh.new(vertices: [[-1,0,-1],[1,0,-1],[0,0,1],
      [-0.1,0.01,-0.1],[0.1,0.01,-0.1],[0,0.01,0.1]],
      triangles: [[0,2,1],[3,5,4]])
  end

  it "separates independent nearby layers while preserving pinned collider vertices" do
    m=mesh
    solver=Gossamer.simulation(mesh: m,pins: {0=>m.vertices[0],1=>m.vertices[1],2=>m.vertices[2]},
      self_collision: 0.05,bend_compliance: nil)
    expect(solver.diagnostics[:self_collision][:contacts]).to eq(3)
    solver.relax(8)
    expect(solver.diagnostics[:self_collision][:max_penetration]).to be < 1e-8
    expect(solver.positions.take(3)).to eq(m.vertices.take(3))
    expect(solver.positions.drop(3).map { |p| p[1] }).to all(be_within(1e-8).of(0.05))
  end

  it "excludes adjacent triangles and sewn equivalent neighbours" do
    m=mesh
    c=described_class.new(mesh: m,thickness: 0.05,seams: [[0,3],[1,4],[2,5]])
    expect(c.candidates(m.vertices)).to be_empty
  end

  it "reports contacts that cannot move rather than hiding them" do
    m=mesh
    s=Gossamer.simulation(mesh: m,self_collision: 0.05,
      pins: m.vertices.each_with_index.to_h { |p,i| [i,p] })
    s.relax
    expect(s.diagnostics[:self_collision][:immovable_contacts]).to eq(3)
    expect(s.positions).to eq(m.vertices)
  end

  it "replays the same contact ordering and result" do
    opts={mesh: mesh,self_collision: 0.05,gravity: [0,0,0]}
    a=Gossamer.simulation(**opts).step(3)
    b=Gossamer.simulation(**opts).step(3)
    expect(a.snapshot).to eq(b.snapshot)
  end
end
