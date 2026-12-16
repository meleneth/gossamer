# frozen_string_literal: true
require_relative "gossamer/vector"
require_relative "gossamer/mesh"
require_relative "gossamer/collision"
require_relative "gossamer/constraint"
require_relative "gossamer/dihedral"
require_relative "gossamer/fabric"
require_relative "gossamer/fabric_descent"
require_relative "gossamer/seam"
require_relative "gossamer/welded_points"
require_relative "gossamer/seam_hinge"
require_relative "gossamer/self_contact"
require_relative "gossamer/sweep"
require_relative "gossamer/surface_contact"
require_relative "gossamer/simulation"
require_relative "gossamer/pattern"

module Gossamer
  VERSION = "0.1.0"

  def self.simulation(**options)
    Simulation.new(**options)
  end
end
