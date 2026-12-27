#!/usr/bin/env ruby
# The scale variation and the members of the PDF set in one run ([uncertainties] of the run card) against separate runs:
#    compare_uncertainties.rb <RSymSQCD> <run card> <relative tolerance> [RSymSQCD options]
# The central cross section must be the same with and without them.
require 'json'
require 'open3'
require 'tmpdir'

program, card, tolerance, *options = ARGV
tolerance = tolerance.to_f

def run(program, card, options)
  Dir.mktmpdir do |dir|
    output, status = Open3.capture2e(program, card, "--output=#{dir}/out", *options)
    abort "RSymSQCD failed:\n#{output}" unless status.success?
    JSON.parse(File.read("#{dir}/out.json"))
  end
end

scale = %w[mu_r mu_f].to_h { |mu| [mu, File.read(card)[/^#{mu}\s*=\s*(\S+)/, 1].to_f] }
varied = run(program, card, options + %w[--set uncertainties.mu_r=3 --set uncertainties.mu_f=3 --set uncertainties.pdf=yes])
plain = run(program, card, options)
failed = varied['cross sections'] != plain['cross sections']
puts 'the central cross sections depend on the uncertainties' if failed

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

set = File.read(card)[/^pdf\s*=\s*(\S+)/, 1]
members = varied['uncertainties']['pdf']
[1, members['LO']['cross sections'].size - 1].each do |m|
  explicit = run(program, card, options + ['--set', "collider.pdf=#{set}/#{m}"])
  %w[LO NLO].each do |order|
    next unless members[order]

    deviation = members[order]['cross sections'][m] / explicit['totals'][order]['res'] - 1
    ok = deviation.abs < tolerance
    failed ||= !ok
    puts format('PDF member %d, %s: relative deviation %.1e %s', m, order, deviation, ok ? '' : 'FAILED')
  end
end

# the 7-point envelope and its linear sum with the PDF uncertainty
total = varied['uncertainties']['scale and pdf']
%w[LO NLO].each do |order|
  next unless result[order]

  sigma = result[order]['cross sections']
  shifts = [0, 1, 2].product([0, 1, 2]).reject { |i, j| (i - j).abs == 2 }.map { |i, j| sigma[i][j] / sigma[1][1] - 1 }
  { 'up' => shifts.max, 'down' => shifts.min }.each do |side, scale_part|
    seven_point = result[order]['relative envelope']['mu_r and mu_f, ratio at most 2'][side]
    pdf_part = members[order]['relative uncertainty']['pdf'][side]
    ok = (seven_point - scale_part).abs < 1e-12 &&
         (total[order]['relative uncertainty'][side] - scale_part - pdf_part).abs < 1e-12
    failed ||= !ok
    puts format('%s, 7-point + PDF %s: %+.4f %s', order, side, total[order]['relative uncertainty'][side], ok ? '' : 'FAILED')
  end
end
exit(failed ? 1 : 0)
