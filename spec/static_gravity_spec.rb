require "gossamer"

RSpec.describe "Gravity-loaded static cloth" do
  let(:mesh) do
    Gossamer::Mesh.new(vertices: [[0,0,0],[1,0,0],[0,-1,0],[1,-1,0]],
      triangles: [[0,2,1],[1,2,3]])
  end
  let(:fabric) do
    Gossamer::Fabric.new(uv: mesh.vertices.map { |x,y,_| [x,y] },
      warp_compliance: 0.01,weft_compliance: 0.01,shear_compliance: 0.01)
  end

  def solver(density,gravity: true)
    Gossamer.simulation(mesh: mesh,fabric: fabric,pins: {0=>mesh.vertices[0],1=>mesh.vertices[1]},
      areal_density: density,fabric_solver: :energy,static_gravity: gravity,
      coupled_bending: true,bend_compliance: 0.01,iterations: 1,trace_iterations: 4)
  end

  it "loads a hanging patch by its areal mass rather than by arbitrary displacement" do
    light=solver(0.1)
    heavy=solver(0.4)
    expect(heavy.particle_masses.sum).to be_within(1e-12).of(0.4)
    expect(light.particle_masses.sum).to be_within(1e-12).of(0.1)
    light.relax
    heavy.relax
    expect(heavy.positions[2][1]).to be < light.positions[2][1]
    expect(heavy.positions[0]).to eq(mesh.vertices[0])
    expect(heavy.diagnostics[:objective_energy][:gravity]).to be < 0
    expect(solver(0.4,gravity: false).relax.positions).to eq(mesh.vertices)
  end

  it "accepts only decreasing combined objective steps in the absence of contact" do
    s=solver(0.4)
    before=s.diagnostics[:objective_energy][:total]
    s.relax(4)
    expect(s.diagnostics[:objective_energy][:total]).to be < before
    s.stage_trace.select { |e| e[:stage]==:fabric }.each do |e|
      step=e[:diagnostics][:fabric_energy][:last_projection]
      expect(step[:after]).to be <= step[:before]
    end
  end

  it "rejects gravity on an entirely unanchored and uncollided patch" do
    expect { Gossamer.simulation(mesh: mesh,fabric: fabric,fabric_solver: :energy,
      static_gravity: true) }.to raise_error(ArgumentError,/attachment or collider/)
  end
end
