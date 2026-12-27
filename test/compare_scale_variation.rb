#!/usr/bin/env ruby
# The scale variation of one run ([uncertainties] of the run card) against separate runs at the varied scales:
#    compare_scale_variation.rb <RSymSQCD> <run card> <relative tolerance> [RSymSQCD options]
# The central cross section must be the same with and without the variation.
require 'json'
require 'open3'
require 'tmpdir'

program, card, tolerance, *options = ARGV
tolerance = tolerance.to_f

def run(program, card, options)
  Dir.mktmpdir do |dir|
    output, status = Open3.capture2e(program, card, "--json-outputfile-name=#{dir}/out", *options)
    abort "RSymSQCD failed:\n#{output}" unless status.success?
    JSON.parse(File.read("#{dir}/out.json"))
  end
end

scale = %w[mu_r mu_f].to_h { |mu| [mu, File.read(card)[/^#{mu}\s*=\s*(\S+)/, 1].to_f] }
varied = run(program, card, options + %w[--set uncertainties.mu_r=3 --set uncertainties.mu_f=3])
plain = run(program, card, options)
failed = varied['cross sections'] != plain['cross sections']
puts 'the central cross sections depend on the variation' if failed

result = varied['uncertainties']['scale']
[[0, 0], [2, 0], [1, 2]].each do |i, j|
  mu_r = result['mu_r factors'][i] * scale['mu_r']
  mu_f = result['mu_f factors'][j] * scale['mu_f']
  explicit = run(program, card, options + ['--set', "collider.mu_r=#{mu_r}", '--set', "collider.mu_f=#{mu_f}"])
  %w[LO NLO].each do |order|
    next unless result[order]

    deviation = result[order]['cross sections'][i][j] / explicit['totals'][order]['res'] - 1
    ok = deviation.abs < tolerance
    failed ||= !ok
    puts format('mu_r = %g, mu_f = %g, %s: relative deviation %.1e %s', mu_r, mu_f, order, deviation, ok ? '' : 'FAILED')
  end
end
exit(failed ? 1 : 0)
