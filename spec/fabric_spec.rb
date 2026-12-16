require "gossamer"

RSpec.describe Gossamer::Fabric do
  let(:mesh) do
    Gossamer::Mesh.new(vertices: [[0,0,0],[1,0,0],[0,1,0]],triangles: [[0,1,2]])
  end
  def fabric(warp: 0.0,weft: 0.0,shear: 0.0,uv: [[0,0],[1,0],[0,1]])
    described_class.new(uv: uv,warp_compliance: warp,weft_compliance: weft,shear_compliance: shear)
  end

  it "measures independent warp, weft and shear strain" do
    cs=fabric.constraints(mesh)
    points=[[0,0,0],[1.2,0,0],[0,1,0]]
    expect(cs.map { |c| c.error(points) }[0]).to be_within(1e-12).of(0.22)
    expect(cs.drop(1).map { |c| c.error(points) }).to eq([0,0])
    shear=[[0,0,0],[1,0,0],[0.3,1,0]]
    expect(cs.last.error(shear)).to be_within(1e-12).of(0.3)
  end

  it "has analytic derivatives for every strain component" do
    p=[[0.2,-0.1,0.4],[1.2,0.3,-0.2],[0.1,1.1,0.3]]
    fabric.constraints(mesh).each do |constraint|
      _,grad=constraint.geometry(p)
      p.each_index do |i|
        3.times do |axis|
          a=p.map(&:dup); b=p.map(&:dup)
          a[i][axis]+=1e-6; b[i][axis]-=1e-6
          numerical=(constraint.geometry(a).first-constraint.geometry(b).first)/2e-6
          expect(grad[i][axis]).to be_within(1e-6).of(numerical)
        end
      end
    end
  end

  it "is invariant to rigid translations and rotations" do
    moved=mesh.vertices.map { |x,y,z| [-y+3,x-7,z+2] }
    expect(fabric.constraints(mesh).map { |c| c.error(moved) }).to all(be < 1e-12)
  end

  it "lets a soft weft stretch while stiff warp recovers" do
    points=[[0,0,0],[1.3,0,0],[0,1.3,0]]
    opts={mesh: mesh,positions: points,pins: {0=>[0,0,0]},iterations: 16}
    a=Gossamer.simulation(**opts,fabric: fabric(warp: 0,weft: 1)).relax
    d=a.diagnostics[:constraints]
    expect(d.keys).not_to include(:stretch)
    expect(d[:warp][:max_error]).to be < 1e-8
    expect(d[:weft][:max_error]).to be > 0.2
    expect(d[:weft][:unit]).to eq(:dimensionless)
  end

  it "rejects degenerate charts" do
    expect { fabric(uv: [[0,0],[1,0],[2,0]]).constraints(mesh) }.to raise_error(ArgumentError)
  end

  it "assigns triangle area mass in kilograms independently of pins" do
    s=Gossamer.simulation(mesh: mesh,areal_density: 0.12,pins: {0=>[0,0,0]})
    expect(s.particle_masses.sum).to be_within(1e-12).of(0.06)
    expect(s.particle_masses).to all(be_within(1e-12).of(0.02))
    expect(s.particle_masses).to be_frozen
  end
end
