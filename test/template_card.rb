#!/usr/bin/env ruby
# Checks run_card.ini, the template with commented alternatives: every process is chosen by uncommenting its
# line, with every model in the brackets of its comment, and must be accepted by RSymSQCD (--list-subprocesses);
# also with all the optional entries uncommented.
# Usage: template_card.rb <RSymSQCD> <run_card.ini>

require 'open3'

exe, card = ARGV
lines = File.readlines(card, chomp: true)

# choices: [process, model]
choices = []
lines.each_with_index do |line, i|
   next unless line =~ /\A#?process = (\S+)/
   name = $1
   models = lines[i - 1][/\[(.*)\]/, 1] or abort "no models given for #{name}"
   models.split(', ').each { |m| choices << [name, m] }
end
abort 'no processes found' if choices.empty?

failed = 0
[false, true].each do |optional|
   choices.each do |process, model|
      section = models = nil
      text = lines.map do |line|
         section = $1 if line =~ /\A\[(\w+)\]/
         models = line[/\[(.*)\]/, 1]&.split(', ') if line.start_with?('# ')
         key, value = line.match(/\A#?(\w+) = (.*)/)&.captures
         if key.nil? then line
         elsif key == 'model' then value == model ? "model = #{value}" : ''
         elsif key == 'process' then value == process ? "process = #{value}" : ''
         elsif section == 'masses' then key == 'top' || models.include?(model) ? "#{key} = #{value}" : ''
         elsif key == 'loop_library' then line
         elsif line.start_with?('#')
            optional && (key != 'squark_flavours' || model != 'Sgluons') ? line[1..] : line
         else line
         end
      end.join("\n")
      # a PDF set that is also installed for the tests on GitHub
      out, status = Open3.capture2e(exe, '-', '--list-subprocesses', '--set', 'collider.pdf=MMHT2014nlo68cl', stdin_data: text + "\n")
      next if status.success?
      failed += 1
      puts "#{model} #{process}#{' with the optional entries' if optional}:\n#{out}"
   end
end
puts "#{choices.size} choices of model and process, #{failed} failures"
exit failed.zero?
