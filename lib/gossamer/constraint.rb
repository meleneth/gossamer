# frozen_string_literal: true
module Gossamer
  class Distance
    attr_reader :a,:b,:rest,:compliance,:kind
    def initialize(a:,b:,rest:,compliance:,kind:)
      @a,@b,@rest,@compliance,@kind=a,b,rest,compliance,kind
      @lambda=0.0
    end
    def reset = @lambda=0.0

    # XPBD: lambda persists over iterations, resets each timestep.
    def project(points,weights,dt)
      delta=Vector.sub(points[b],points[a])
      length=Vector.norm(delta)
      wa,wb=weights[a],weights[b]
      return if length<=1e-12 || wa+wb==0
      alpha=compliance/(dt*dt)
      dl=(-(length-rest)-alpha*@lambda)/(wa+wb+alpha)
      @lambda+=dl
      n=Vector.mul(delta,1.0/length)
      points[a]=Vector.sub(points[a],Vector.mul(n,wa*dl)) if wa>0
      points[b]=Vector.add(points[b],Vector.mul(n,wb*dl)) if wb>0
    end
    def error(points) = (Vector.norm(Vector.sub(points[b],points[a]))-rest).abs
  end
end
