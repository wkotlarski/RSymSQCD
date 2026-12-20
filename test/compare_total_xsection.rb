#!/usr/bin/env ruby
# Runs RSymSQCD on a run card and compares the total cross section (the sum of
# all channels and parts) with a reference value within a relative tolerance.
#
# usage: compare_total_xsection.rb <RSymSQCD> <card> <reference in fb> <relative tolerance>

require 'json'
require 'securerandom'

exe, card, ref, tol = ARGV[0], ARGV[1], ARGV[2].to_f, ARGV[3].to_f

uuid = SecureRandom.uuid
system(exe, "--card=#{card}", "--json-outputfile-name=#{uuid}")
exit 1 if $?.exitstatus != 0

content = JSON.parse(File.read("#{uuid}.json"))
total = 0.0
err2 = 0.0
content["cross sections"].each_value do |channel|
  channel.each_value do |part|
    total += part["res"]
    err2 += part["err"]**2
  end
end

diff = (total - ref)/ref
puts "total: #{total} +/- #{Math.sqrt(err2)} fb, reference: #{ref} fb, relative difference: #{sprintf('%.2e', diff)} (tolerance #{tol})"
exit 1 if diff.abs > tol

File.delete("#{uuid}.json") if File.exist?("#{uuid}.json")
