# frozen_string_literal: true
module Gossamer
  # Quasistatic global descent on the weighted strain energy. This is a
  # separate numerical method from XPBD, not a modification of its lambdas.
  # Compliance must be positive: hard constraints are not penalty terms.
  class FabricDescent
    ARMIJO=1e-4
    attr_reader :constraints,:max_trials

    def initialize(constraints,max_trials: 24)
      raise ArgumentError,"empty fabric energy" if constraints.empty?
      unless constraints.all? { |c| c.is_a?(Strain) && c.compliance.finite? && c.compliance>0 }
        raise ArgumentError,"energy fabric requires positive finite compliance"
      end
      unless max_trials.is_a?(Integer) && max_trials.between?(1,64)
        raise ArgumentError,"invalid line search budget"
      end
      @constraints=constraints.dup.freeze
      @max_trials=max_trials
      # Scale the objective by a common positive constant to avoid
      # unnecessarily large numbers; relative stiffness is unchanged.
      reference=constraints.map(&:compliance).min
      @stiffness=constraints.map { |c| reference/c.compliance }.freeze
      raise ArgumentError,"fabric stiffness underflow" unless @stiffness.all? { |k| k>0 }
    end

    def energy(points)
      constraints.each_with_index.sum do |c,i|
        0.5*@stiffness[i]*c.error(points)**2
      end
    end

    def project(points,weights)
      gradient={}
      diagonal=Hash.new(0.0)
      before=0.0
      constraints.each_with_index do |c,i|
        value,derivatives=c.geometry(points)
        residual=value-c.rest
        k=@stiffness[i]
        before+=0.5*k*residual**2
        terms={}
        c.indices.zip(derivatives).each do |index,g|
          r=points.respond_to?(:representative) ? points.representative(index) : index
          next if weights[r].zero?
          terms[r]=Vector.add(terms.fetch(r,[0.0,0.0,0.0]),g)
        end
        terms.each do |r,g|
          gradient[r]=Vector.add(gradient.fetch(r,[0.0,0.0,0.0]),Vector.mul(g,k*residual))
          diagonal[r]+=k*Vector.norm2(g)
        end
      end
      raise FloatDomainError,"nonfinite fabric energy" unless before.finite?
      # Positive diagonal Gauss-Newton preconditioner. No time-step or
      # mass scaling is needed for this static energy subproblem.
      direction={}
      gradient.keys.sort.each do |r|
        d=diagonal[r]
        next unless d.finite? && d>1e-24
        direction[r]=Vector.mul(gradient[r],-1.0/d)
      end
      slope=direction.sum { |r,v| Vector.dot(gradient.fetch(r),v) }
      raise FloatDomainError,"nonfinite fabric descent direction" unless slope.finite?
      return report(:stationary,before,before,0.0,0) unless slope<0
      original=direction.keys.to_h { |r| [r,points[r].dup] }
      accepted=false
      begin
        max_trials.times do |trial|
          scale=0.5**trial
          direction.each do |r,v|
            points[r]=Vector.add(original.fetch(r),Vector.mul(v,scale))
          end
          after=energy(points)
          if after.finite? && after<=before+ARMIJO*scale*slope && after<before
            accepted=true
            return report(:accepted,before,after,scale,trial+1)
          end
        end
        report(:budget,before,before,0.0,max_trials)
      ensure
        original.each { |r,p| points[r]=p } unless accepted
      end
    end

    private

    def report(status,before,after,scale,trials)
      {status: status,before: before,after: after,scale: scale,trials: trials}.freeze
    end
  end
end
