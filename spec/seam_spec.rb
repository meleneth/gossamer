require "gossamer"

RSpec.describe Gossamer::Seam do
  it "closes a gap using inverse mass weighting without moving a pinned point" do
    seam=described_class.new(a: 0,b: 1,compliance: 0)
    points=[[0,0,0],[1,2,3]]
    seam.project(points,[0,1],1.0/120)
    expect(points).to eq([[0,0,0],[0,0,0]])
    expect(seam.error(points)).to eq(0)
  end

  it "preserves the weighted centre and remains finite at zero separation" do
    seam=described_class.new(a: 0,b: 1,compliance: 0)
    points=[[0,0,0],[3,0,0]]
    2.times { seam.project(points,[1,2],1.0/120) }
    expect(points).to eq([[1,0,0],[1,0,0]])
  end

  it "joins independently meshed panels without welding topology" do
    mesh=Gossamer::Mesh.new(vertices: [[0,0,0],[1,0,0],[0,1,0],[2,0,0],[3,0,0],[2,1,0]],
      triangles: [[0,1,2],[3,4,5]])
    a=Gossamer.simulation(mesh: mesh,pins: {0=>mesh.vertices[0]},
      seams: [[0,3],[3,0]],bend_compliance: nil).relax(20)
    expect(a.diagnostics[:constraints][:seam][:max_error]).to be < 1e-9
    expect(a.mesh.triangles).to eq(mesh.triangles)
    expect(a.mesh.vertices.size).to eq(6)
    expect(a.positions[0]).to eq(mesh.vertices[0])
  end
end
