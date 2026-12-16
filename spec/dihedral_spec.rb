require "gossamer"

RSpec.describe Gossamer::Dihedral do
  let(:points) { [[0.0,0,0],[1.0,0,0],[0.25,1,0],[0.7,-0.8,0]] }
  def hinge(points,compliance=0)
    described_class.new(indices: [0,1,2,3],points: points,compliance: compliance)
  end

  it "has a flat rest angle and distinguishes signed folds" do
    h=hinge(points)
    expect(h.rest).to eq(0.0)
    p=points.map(&:dup); p[2][2]=0.5
    q=points.map(&:dup); q[2][2]=-0.5
    expect(h.geometry(p).first).to be < 0
    expect(h.geometry(q).first).to be > 0
  end

  it "matches finite difference derivatives on a nonplanar hinge" do
    p=[[0.1,-0.2,0.3],[1.1,0.2,-0.1],[0.4,1.2,0.4],[0.7,-0.8,0.6]]
    h=hinge(p)
    _,g=h.geometry(p)
    p.each_index do |i|
      3.times do |axis|
        plus=p.map(&:dup); minus=p.map(&:dup)
        plus[i][axis]+=1e-6; minus[i][axis]-=1e-6
        numerical=described_class.wrap(h.geometry(plus).first-h.geometry(minus).first)/2e-6
        expect(g[i][axis]).to be_within(1e-6).of(numerical)
      end
    end
  end

  it "returns a folded hinge toward its authored rest angle without moving pins" do
    h=hinge(points)
    p=points.map(&:dup); p[2][2]=0.7
    before=h.error(p)
    12.times { h.project(p,[0,0,1,0],1.0/120) }
    expect(h.error(p)).to be < before*1e-5
    expect(p.values_at(0,1,3)).to eq(points.values_at(0,1,3))
  end

  it "keeps nonflat authored rest geometry at equilibrium" do
    p=points.map(&:dup); p[2][2]=0.5
    mesh=Gossamer::Mesh.new(vertices: p,triangles: [[0,1,2],[1,0,3]])
    s=Gossamer.simulation(mesh: mesh).relax
    expect(s.positions).to eq(mesh.vertices)
    expect(s.diagnostics[:constraints][:bend][:unit]).to eq(:radians)
    expect(s.diagnostics[:constraints][:bend][:max_error]).to eq(0.0)
  end

  it "reports a collapsed current hinge as undefined rather than a zero error" do
    mesh=Gossamer::Mesh.new(vertices: points,triangles: [[0,1,2],[1,0,3]])
    p=points.map(&:dup); p[2]=[0.5,0,0]
    s=Gossamer.simulation(mesh: mesh,positions: p)
    expect(s.diagnostics[:constraints][:bend][:undefined]).to eq(1)
    expect(s.diagnostics[:constraints][:bend][:max_error]).to be_nil
  end
end
