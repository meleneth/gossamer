require "gossamer"

RSpec.describe Gossamer::SeamHinge do
  let(:points) { [[0,0,0],[1,0,0],[0,0,0],[1,0,0],[0.2,1,0.3],[0.8,-1,0.2]] }
  let(:mesh) { Gossamer::Mesh.new(vertices: points,triangles: [[0,1,4],[3,2,5]]) }

  it "maps virtual hinge gradients back to every physical panel vertex" do
    h=described_class.new(indices: [0,1,2,3,4,5],points: points,compliance: 0,rest_angle: 0)
    _,grad=h.geometry(points)
    points.each_index do |i|
      3.times do |axis|
        a=points.map(&:dup); b=points.map(&:dup)
        a[i][axis]+=1e-6; b[i][axis]-=1e-6
        derivative=Gossamer::Dihedral.wrap(h.geometry(a).first-h.geometry(b).first)/2e-6
        expect(grad[i][axis]).to be_within(1e-6).of(derivative)
      end
    end
  end

  it "relaxes a sewn hinge toward a specified angle with paired edge pins" do
    s=Gossamer.simulation(mesh: mesh,pins: (0..3).to_h { |i| [i,points[i]] },
      seams: [[0,2],[1,3]],seam_hinges: [[[0,1],[2,3],0.0]],seam_bend_compliance: 0)
    before=s.diagnostics[:constraints][:seam_bend][:max_error]
    s.relax(20)
    expect(s.diagnostics[:constraints][:seam_bend][:max_error]).to be < before*0.01
    expect(s.diagnostics[:constraints][:seam_bend][:unit]).to eq(:radians)
    expect(s.positions.take(4)).to eq(points.take(4))
  end

  it "rejects missing seam pairs" do
    expect { Gossamer.simulation(mesh: mesh,seam_hinges: [[[0,1],[2,3],0]]) }.to raise_error(ArgumentError)
  end
end
