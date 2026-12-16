# frozen_string_literal: true
module Gossamer
  # A stable equivalence relation over authored panel indices. Each group
  # has one physical position and the sum of its members' masses.
  # Rest vertices, triangle indices and material coordinates stay separate.
  class WeldedPoints
    include Enumerable
    attr_reader :size,:representatives,:mapping,:weights

    def initialize(points:,masses:,pairs:,pins:)
      @size=points.size
      parent=Array.new(size) { |i| i }
      root=->(i) { i=parent[i] while parent[i]!=i; i }
      pairs.each do |a,b|
        x,y=root.call(a),root.call(b)
        parent[[x,y].max]=[x,y].min
      end
      @mapping=parent.each_index.map { |i| root.call(i) }.freeze
      groups=(0...size).group_by { |i| representative(i) }
      @representatives=groups.keys.sort.freeze
      @data={}
      @weights=Array.new(size)
      groups.each do |r,ids|
        mass=ids.sum { |i| masses.fetch(i) }
        raise ArgumentError,"invalid welded mass" unless mass.finite? && mass>0
        targets=ids.filter_map { |i| pins[i] }.uniq
        raise ArgumentError,"conflicting pins in welded seam" if targets.size>1
        p=if !targets.empty?
          targets.first.dup
        elsif ids.all? { |i| points[i]==points[r] }
          points[r].dup
        else
          3.times.map { |axis| ids.sum { |i| points[i][axis]*(masses[i]/mass) } }
        end
        @data[r]=p
        ids.each { |i| @weights[i]=targets.empty? ? 1.0/mass : 0.0 }
      end
      @weights.freeze
    end

    def representative(i) = mapping.fetch(i)
    def [](i) = @data.fetch(representative(i))
    alias fetch []

    def []=(i,value)
      @data[representative(i)]=value
    end

    def each_index(&block)
      return enum_for(:each_index) unless block
      size.times(&block)
    end

    def each
      return enum_for(:each) unless block_given?
      each_index { |i| yield self[i] }
      self
    end

    # Validate every alias before changing state. Velocities use the
    # original index space in snapshots, but must agree within each group.
    def validate_state!(points,speeds)
      each_index do |i|
        r=representative(i)
        unless points[i]==points[r] && speeds[i]==speeds[r]
          raise ArgumentError,"snapshot violates welded seam"
        end
        if weights[i].zero? && (points[i]!=self[i] || !speeds[i].all?(&:zero?))
          raise ArgumentError,"snapshot violates welded pin"
        end
      end
    end

    def restore_positions(points)
      representatives.each { |i| self[i]=points.fetch(i) }
      self
    end
  end
end
