require "gossamer"

RSpec.describe "Welded seam degrees of freedom" do
  let(:mesh) do
    Gossamer::Mesh.new(vertices: [[0,0,0],[1,0,0],[0,1,0],[1,0,0],[2,0,0],[1,1,0]],
      triangles: [[0,1,2],[3,4,5]])
  end

  it "uses the combined mass and updates every alias through either index" do
    w=Gossamer::WeldedPoints.new(points: [[0,0,0],[3,0,0],[4,0,0]],masses: [2,1,3],
      pairs: [[0,1],[1,2]],pins: {})
    expect(w.representatives).to eq([0])
    expect(w[0][0]).to be_within(1e-12).of(2.5)
    expect(w.weights).to all(be_within(1e-12).of(1.0/6))
    w[2]=[9,8,7]
    expect(w.to_a).to eq([[9,8,7],[9,8,7],[9,8,7]])
  end

  it "keeps seam separation exactly zero during fabric and body projections" do
    p=mesh.vertices.map(&:dup)
    p[4]=[2.5,-0.1,0.2]
    p[1]=p[3]=[1,-0.1,0]
    opts={mesh: mesh,positions: p,seams: [[1,3]],seam_mode: :welded,
      pins: {0=>mesh.vertices[0]},colliders: [Gossamer::Collision::Plane.new],
      iterations: 2,trace_iterations: 2}
    fabric=Gossamer::Fabric.new(uv: mesh.vertices.map { |x,y,_| [x,y] },
      warp_compliance: 0,weft_compliance: 0,shear_compliance: 0)
    s=Gossamer.simulation(**opts,fabric: fabric).relax(2)
    expect(s.positions[1]).to eq(s.positions[3])
    expect(s.stage_trace.map { |t| t[:diagnostics][:constraints][:seam][:max_error] }).to all(eq(0.0))
    expect(s.mesh.triangles).to eq(mesh.triangles)
    expect(s.rest_mesh).to equal(mesh)
  end

  it "integrates gravity once per physical point and replays a JSON snapshot" do
    opts={mesh: mesh,seams: [[1,3]],seam_mode: :welded,timestep: 0.1,damping: 0,
      gravity: [0,-10,0],bend_compliance: nil}
    a=Gossamer.simulation(**opts).step
    expect(a.positions[1][1]).to be_within(1e-10).of(-0.1)
    expect(a.positions[1]).to eq(a.positions[3])
    b=Gossamer.simulation(**opts).restore(JSON.parse(JSON.generate(a.snapshot)))
    expect(b.step(3).snapshot).to eq(a.step(3).snapshot)
    bad=JSON.parse(JSON.generate(a.snapshot))
    bad["positions"][3][0]+=1
    expect { b.restore(bad) }.to raise_error(ArgumentError,/welded seam/)
  end

  it "propagates a pin and rejects conflicting pins or collapsed triangles" do
    s=Gossamer.simulation(mesh: mesh,seams: [[1,3]],seam_mode: :welded,pins: {1=>[1,0,0]}).step(3)
    expect(s.positions[3]).to eq([1,0,0])
    expect { Gossamer.simulation(mesh: mesh,seams: [[1,3]],seam_mode: :welded,
      pins: {1=>[1,0,0],3=>[1,1,0]}) }.to raise_error(ArgumentError,/conflicting pins/)
    expect { Gossamer.simulation(mesh: mesh,seams: [[0,1]],seam_mode: :welded) }.to raise_error(ArgumentError,/collapses/)
    expect { Gossamer.simulation(mesh: mesh,seams: [[1,3]],seam_mode: :welded,
      seam_compliance: 0.1) }.to raise_error(ArgumentError,/zero compliance/)
  end

  it "supports seam bending through combined gradients" do
    points=[[0,0,0],[1,0,0],[0,0,0],[1,0,0],[0.2,1,0.3],[0.8,-1,0.2]]
    m=Gossamer::Mesh.new(vertices: points,triangles: [[0,1,4],[3,2,5]])
    s=Gossamer.simulation(mesh: m,seams: [[0,2],[1,3]],seam_mode: :welded,
      seam_hinges: [[[0,1],[2,3],0]],seam_bend_compliance: 0,iterations: 16)
    before=s.diagnostics[:constraints][:seam_bend][:max_error]
    s.relax(8)
    expect(s.diagnostics[:constraints][:seam_bend][:max_error]).to be < before
    expect(s.positions[0]).to eq(s.positions[2])
    expect(s.positions[1]).to eq(s.positions[3])
  end
end
