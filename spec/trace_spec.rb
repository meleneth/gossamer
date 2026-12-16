require "gossamer"

RSpec.describe "Solver stage diagnostics" do
  it "traces stages without changing the result or replay state" do
    mesh=Gossamer::Mesh.new(vertices: [[0,0,0],[1,0,0],[0,1,0]],triangles: [[0,1,2]])
    opts={mesh: mesh,positions: [[0,-0.1,0],[1,-0.1,0],[0,0.9,0]],
      colliders: [Gossamer::Collision::Plane.new],iterations: 2}
    plain=Gossamer.simulation(**opts).relax(2)
    traced=Gossamer.simulation(**opts,trace_iterations: 1).relax(2)
    expect(traced.snapshot).to eq(plain.snapshot)
    expect(traced.stage_trace.map { |s| s[:stage] }).to eq([:start,:stretch,:body_contact])
    first,last=traced.stage_trace.values_at(0,-1)
    expect(first[:diagnostics][:max_sample_penetration]).to be > 0
    expect(last[:diagnostics][:max_sample_penetration]).to be < 1e-8
    expect(last[:max_displacement]).to be > 0
    expect(last[:diagnostics][:constraints][:stretch][:worst_vertices].size).to eq(2)
    traced.stage_trace.clear
    expect(traced.stage_trace.size).to eq(3)
  end
end
