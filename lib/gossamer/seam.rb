# frozen_string_literal: true
module Gossamer
  # Three Cartesian XPBD constraints joining duplicated panel vertices.
  # Zero target separation is well-defined even at a fully closed seam.
  class Seam
    attr_reader :a,:b,:compliance
    def kind = :seam
    def rest = 0.0

    def initialize(a:,b:,compliance:)
      @a,@b,@compliance=a,b,compliance
      reset
    end
    def reset = @lambda=[0.0,0.0,0.0]

    def project(points,weights,dt)
      wa,wb=weights[a],weights[b]
      return if wa+wb==0
      alpha=compliance/(dt*dt)
      delta=Vector.sub(points[b],points[a])
      dl=3.times.map { |i| (-delta[i]-alpha*@lambda[i])/(wa+wb+alpha) }
      @lambda=Vector.add(@lambda,dl)
      points[a]=Vector.sub(points[a],Vector.mul(dl,wa)) if wa>0
      points[b]=Vector.add(points[b],Vector.mul(dl,wb)) if wb>0
    end
    def error(points) = Vector.norm(Vector.sub(points[b],points[a]))
  end
end
