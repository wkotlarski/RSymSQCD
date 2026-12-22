#!/usr/bin/env ruby
# Runs RSymSQCD on a run card and compares every part (tree, virtual, SC, HnonC)
# of every channel with a reference JSON output.
#
# usage: compare_json_outputs.rb <RSymSQCD> <card> <reference JSON> [<relative tolerance> [<RSymSQCD options>...]]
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

exe, card, ref_file = ARGV[0], ARGV[1], ARGV[2]
rel_tol = ARGV[3] ? ARGV[3].to_f : 1e-5
options = ARGV[4..] || []

uuid = SecureRandom.uuid
system(exe, "--card=#{card}", "--json-outputfile-name=#{uuid}", *options)
exit 1 if $?.exitstatus != 0

content_ref = JSON.parse(File.read(ref_file))
content_new = JSON.parse(File.read("#{uuid}.json"))

failed = false
content_ref["cross sections"].each do |channel, parts|
  unless content_new["cross sections"].key?(channel)
    puts "#{channel}: missing in the new output"
    failed = true
    next
  end
  parts.each do |part, ref|
    new = content_new["cross sections"][channel][part]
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

# if the test passed, delete the output
File.delete("#{uuid}.json") if File.exist?("#{uuid}.json")
