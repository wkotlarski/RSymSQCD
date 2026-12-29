#!/usr/bin/env ruby
# Runs RSymSQCD on a run card and compares every part (born, virt, sc, hard)
# of every channel with a reference JSON output, or compares two existing JSON
# outputs.
#
# usage: compare_json_outputs.rb <RSymSQCD> <card> <reference JSON> [<relative tolerance> [<RSymSQCD options>...]]
#        compare_json_outputs.rb <new JSON> <reference JSON> [<relative tolerance>]
#
# A part passes if it agrees within 3.5 sigma (combined errors) or within the
# relative tolerance (default 1e-5). 3.5 sigma: the test suite compares a few
# hundred Monte Carlo results, of which a 2 sigma cut would fail ~5 % by chance
# once the random numbers change (3.5 sigma: 5e-4). The relative tolerance: the
# error estimates of the deterministic integrators (Cuhre, Divonne,
# Gauss-Kronrod) aren't statistical, and a change of the integration method can
# move a result by more than its quoted error.

require 'json'
require 'securerandom'

run = !ARGV[0].to_s.end_with?('.json')
abort 'usage: see the top of this script' if ARGV.size < (run ? 3 : 2)

if run
  exe, card, ref_file, tolerance, *options = ARGV
  new_file = "#{SecureRandom.uuid}.json"
  system(exe, card, "--output=#{new_file}", *options)
  exit 1 if $?.exitstatus != 0
else
  new_file, ref_file, tolerance = ARGV
end
rel_tol = tolerance ? tolerance.to_f : 1e-5

content_ref = JSON.parse(File.read(ref_file))
content_new = JSON.parse(File.read(new_file))

failed = false
(content_new["cross sections"].keys - content_ref["cross sections"].keys).each do |channel|
  puts "#{channel}: only in the new output, not compared"
end
content_ref["cross sections"].each do |channel, parts|
  unless content_new["cross sections"].key?(channel)
    puts "#{channel}: missing in the new output"
    failed = true
    next
  end
  parts.each do |part, ref|
    next if part == "id"

    new = content_new["cross sections"][channel][part]
    if new.nil?
      puts "#{channel} #{part}: missing in the new output"
      failed = true
      next
    end
    xsec_ref, err_ref = ref["res"], ref["err"]
    xsec_new, err_new = new["res"], new["err"]

    if xsec_new.nil? || err_new.nil? || err_ref < 0 || err_new < 0
      puts "#{channel} #{part}: invalid result #{xsec_new} +/- #{err_new}"
      failed = true
      next
    end

    diff = (xsec_ref - xsec_new).abs
    err = Math.sqrt(err_ref**2 + err_new**2)
    sigma = err > 0 ? diff/err : (diff > 0 ? Float::INFINITY : 0.0)
    rel = xsec_ref != 0 ? diff/xsec_ref.abs : diff
    ok = sigma <= 3.5 || rel <= rel_tol
    puts "#{channel} #{part}: differ by #{sprintf('%.1f', sigma)}σ, relative #{sprintf('%.1e', rel)} " \
         "(#{xsec_ref} +/- #{err_ref} vs. #{xsec_new} +/- #{err_new})#{ok ? '' : '  FAILED'}"
    failed ||= !ok
  end
end

exit 1 if failed

# if the test passed, delete the output of the run
File.delete(new_file) if run
