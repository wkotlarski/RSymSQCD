#!/usr/bin/env ruby
# Compares total cross sections (the sum of all channels and parts of a run), or
# ratios of them such as K factors, with published values.
#
# usage: compare_value.rb <RSymSQCD> <run>... <check>...
#
#   run    "<name>=<RSymSQCD arguments separated by '|'>", the first argument
#          being the card, e.g. "NLO=card.ini|--set|collider setup.pdf=CT14nlo"
#   check  "<name>[/<name>]:<reference>:<tolerance>", e.g. "NLO/LO:1.51:digits"
#          <reference> as printed in the table; <tolerance> is relative, or
#          "digits" for half a unit of the last printed digit, or
#          "digits:<x>" for the larger of the two
#
# Every run is done once, then all checks are made.

require 'json'
require 'securerandom'

exe = ARGV[0]
runs = {}
checks = []
ARGV[1..].each do |arg|
  if arg.include?('=') && !arg.include?(':')
    name, spec = arg.split('=', 2)
    runs[name] = spec.split('|')
  else
    checks << arg.split(':', 3)
  end
end

def digits_tolerance(str)
  mantissa = str.sub(/[eE].*/, '')
  decimals = mantissa.include?('.') ? mantissa.split('.')[1].length : 0
  exponent = str =~ /[eE]([-+]?\d+)/ ? Regexp.last_match(1).to_i : 0
  0.5 * 10.0**(exponent - decimals) / str.to_f.abs
end

def tolerance(ref_str, tol_str)
  return tol_str.to_f unless tol_str.start_with?('digits')

  floor = tol_str.include?(':') ? tol_str.split(':')[1].to_f : 0.0
  [digits_tolerance(ref_str), floor].max
end

totals = runs.to_h do |name, (card, *options)|
  uuid = SecureRandom.uuid
  system(exe, "--card=#{card}", "--json-outputfile-name=#{uuid}", *options)
  exit 1 if $?.exitstatus != 0
  content = JSON.parse(File.read("#{uuid}.json"))
  File.delete("#{uuid}.json")
  total = content["cross sections"].each_value.sum { |channel| channel.each_value.sum { |part| part["res"] } }
  puts "#{name} (#{[card, *options].join(' ')}): #{total} fb"
  [name, total]
end

failed = false
checks.each do |expr, ref_str, tol_str|
  num, den = expr.split('/')
  value = den ? totals.fetch(num) / totals.fetch(den) : totals.fetch(num)
  ref = ref_str.to_f
  tol = tolerance(ref_str, tol_str)
  diff = (value - ref) / ref
  ok = diff.abs <= tol
  failed ||= !ok
  puts "#{expr} = #{value.round(6)}, published #{ref_str}: relative difference #{format('%+.2e', diff)} " \
       "(tolerance #{format('%.1e', tol)})#{ok ? '' : '  FAILED'}"
end

exit 1 if failed
