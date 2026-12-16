require "gossamer"

RSpec.describe Gossamer::FabricDescent do
  let(:mesh) do
    Gossamer::Mesh.new(vertices: [[0,0,0],[0.1,0,0],[0,0.04,0],
      [0.1,0,0],[0.2,0,0],[0.1,0.04,0]],triangles: [[0,1,2],[3,4,5]])
  end
  let(:fabric) do
    Gossamer::Fabric.new(uv: mesh.vertices.map { |x,y,_| [x,y] },
      warp_compliance: 1e-8,weft_compliance: 3e-8,shear_compliance: 1e-6)
  end

  def options
    {mesh: mesh,fabric: fabric,positions: [[0,0,0],[0.16,0,0],[0.03,0.02,0],
      [0.16,0,0],[0.25,0.06,0],[0.11,0.08,0.02]],
      seams: [[1,3]],seam_mode: :welded,pins: {0=>[0,0,0]},
      areal_density: 0.14,bend_compliance: nil,fabric_solver: :energy,
      iterations: 1}
  end

  it "reduces the global weighted objective on a distorted sewn patch" do
    s=Gossamer.simulation(**options,trace_iterations: 8)
    before=s.diagnostics[:fabric_energy][:value]
    s.relax(8)
    expect(s.diagnostics[:fabric_energy][:value]).to be < before
    traces=s.stage_trace.select { |e| e[:stage]==:fabric }
    expect(traces.size).to eq(8)
    traces.each do |e|
      result=e[:diagnostics][:fabric_energy][:last_projection]
      expect(result[:after]).to be <= result[:before]
      expect(e[:diagnostics][:constraints][:seam][:max_error]).to eq(0.0)
    end
    expect(s.positions[0]).to eq([0,0,0])
    expect(s.positions[1]).to eq(s.positions[3])
  end

  it "keeps a rest state stationary and rejects unsupported dynamic integration" do
    s=Gossamer.simulation(mesh: mesh,fabric: fabric,fabric_solver: :energy)
    s.relax
    expect(s.positions).to eq(mesh.vertices)
    expect(s.diagnostics[:fabric_energy][:last_projection][:status]).to eq(:stationary)
    expect { s.step }.to raise_error(ArgumentError,/static/)
  end

  it "replays the same static solution after JSON restoration" do
    a=Gossamer.simulation(**options).relax(3)
    b=Gossamer.simulation(**options).restore(JSON.parse(JSON.generate(a.snapshot)))
    expect(a.relax(3).snapshot).to eq(b.relax(3).snapshot)
  end

  it "rejects hard fabric penalties instead of silently changing their meaning" do
    hard=Gossamer::Fabric.new(uv: fabric.uv,warp_compliance: 0,
      weft_compliance: 1e-8,shear_compliance: 1e-8)
    expect { Gossamer.simulation(mesh: mesh,fabric: hard,fabric_solver: :energy) }.
      to raise_error(ArgumentError,/positive finite compliance/)
  end
end
