require "gossamer"

RSpec.describe Gossamer::Pattern do
  def rectangle
    {a: [0,0],b: [1,0],c: [1,1],d: [0,1]}
  end

  def assembly
    outline=rectangle
    described_class.define do
      refine 2
      panel :front,outline: outline do
        edge :join,:b,:c
        edge :waist,:c,:d
      end
      panel :back,outline: outline,origin: [1,0,0] do
        edge :join,:a,:d
      end
      sew :side,[:front,:join],[:back,:join],angle: 0.0
      attach :front,:waist
    end
  end

  it "triangulates a concave polygon with consistent winding and exact total area" do
    outline={a: [0,0],b: [2,0],c: [2,2],d: [1,1],e: [0,2]}
    p=described_class.define { panel :notch,outline: outline }
    expect(p.mesh.triangles.size).to eq(3)
    areas=p.mesh.triangles.map do |ids|
      a,b,c=ids.map { |i| p.mesh.vertices[i] }
      Gossamer::Vector.cross(Gossamer::Vector.sub(b,a),Gossamer::Vector.sub(c,a))[2]*0.5
    end
    expect(areas).to all(be > 0)
    expect(areas.sum).to eq(3.0)
  end

  it "supports clockwise outlines and rejects crossing boundaries" do
    outline=rectangle.to_a.reverse.to_h
    p=described_class.define { panel :clockwise,outline: outline }
    expect(p.mesh.triangles.size).to eq(2)
    crossed={a: [0,0],b: [1,1],c: [0,1],d: [1,0]}
    expect { described_class.define { panel :bad,outline: crossed } }.to raise_error(ArgumentError)
  end

  it "refines conformingly and pairs every sample of a named seam" do
    p=assembly
    expect(p.mesh.triangles.size).to eq(64)
    expect(p.panels[:front].size).to eq(25)
    expect(p.seams.size).to eq(5)
    expect(p.seam_hinges.size).to eq(4)
    expect(p.pins.size).to eq(5)
    p.seams.each { |a,b| expect(p.positions[a]).to eq(p.positions[b]) }
    expect(p.mesh.edge_faces.values.map(&:size).max).to eq(2)
  end

  it "keeps material coordinates and rest shape independent of initial placement" do
    outline=rectangle
    p=described_class.define do
      panel :bias,outline: outline,grain: Math::PI/2 do
        place { |x,y| [x*2,y,4] }
      end
    end
    expect(p.mesh.vertices[1]).to eq([1,0,0])
    expect(p.positions[1]).to eq([2,0,4])
    expect(p.uv[1][0]).to be_within(1e-12).of(0)
    expect(p.uv[1][1]).to be_within(1e-12).of(-1)
  end

  it "compiles directly into a deterministic solver without altering panel topology" do
    p=assembly
    fabric=p.fabric(warp_compliance: 0,weft_compliance: 0,shear_compliance: 0)
    s=p.simulation(fabric: fabric,areal_density: 0.14).relax(2)
    expect(s.mesh.triangles).to eq(p.mesh.triangles)
    expect(s.diagnostics[:constraints][:seam][:max_error]).to be < 1e-9
    expect(s.diagnostics[:constraints][:seam_bend][:max_error]).to be < 1e-9
    expect(s.particle_masses.sum).to be_within(1e-12).of(0.28)
    expect(s.snapshot).to eq(p.simulation(fabric: fabric,areal_density: 0.14).relax(2).snapshot)
  end

  it "reverses correspondence explicitly and preserves unequal physical seam lengths" do
    outline=rectangle
    wide={a: [0,0],b: [2,0],c: [2,1],d: [0,1]}
    p=described_class.define do
      panel :one,outline: outline do
        edge :hem,:a,:b
      end
      panel :two,outline: wide do
        edge :hem,:a,:b
      end
      sew :gather,[:one,:hem],[:two,:hem],reverse: true
    end
    expect(p.seam_names[:gather]).to eq([[0,5],[1,4]])
    expect(p.mesh.vertices[5][0]).to eq(2)
  end

  it "rejects noncontiguous edges and mismatched seam sampling" do
    outline=rectangle
    expect do
      described_class.define do
        panel :a,outline: outline do
          edge :bad,:a,:c
        end
      end
    end.to raise_error(ArgumentError)
    expect do
      described_class.define do
        panel :a,outline: outline do
          edge :join,:a,:b,:c
        end
        panel :b,outline: outline do
          edge :join,:a,:b
        end
        sew :bad,[:a,:join],[:b,:join]
      end
    end.to raise_error(ArgumentError)
  end
end
