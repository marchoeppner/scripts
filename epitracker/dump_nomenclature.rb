#!/usr/bin/env ruby
# == NAME
# script.rb
#
# == AUTHOR
#  Marc Hoeppner, mphoeppner@gmail.com

require 'optparse'
require 'ostruct'
require 'epitracker'

### Get the script arguments and open relevant files
options = OpenStruct.new()
opts = OptionParser.new()
opts.on("-s","--schema", "=SCHEMA","The reference schema") {|argument| options.schema = argument }
opts.on("-d","--db", "=DB","Path to db file") {|argument| options.db = argument }
opts.on("-o","--outfile", "=OUTFILE","Output file") {|argument| options.outfile = argument }
opts.on("-h","--help","Display the usage information") {
    puts opts
    exit
}

opts.parse! 

options.db ? db_file = options.db : db_file = "/work_syn/ngs/projects/epitracker/db/development.sqlite3"

Epitracker::DBConnection.connect({database: db_file})

schema = Epitracker::CgmlstSchema.find_by_name(options.schema)

profiles = schema.cgmlst_profiles

partitions = schema.cgmlst_partitions.sort_by {|part| part.distance.to_i }
current_analysis = schema.cluster_analyses.last

if partitions.empty?
    warn "No partitions configured for this schema, exiting..."
    exit
end

puts "sequence\t" + partitions.map {|part| part.partition.downcase }.join("\t")

bucket = {}

partitions.each do |partition|

    xref_analysis_partition = Epitracker::XrefAnalysisPartition.where(cluster_analysis_id: current_analysis.id, cgmlst_partition_id: partition.id).last

    profiles.each do |profile|
        sample = profile.assembly.sample.name
        xlink = Epitracker::XrefProfileAnalysisPartitionCluster.where(cgmlst_profile_id: profile.id, xref_analysis_partition_id: xref_analysis_partition.id).last
        cluster = xlink.cluster

        bucket.has_key?(sample) ? bucket[sample] << cluster.name : bucket[sample] = [ cluster.name ]
    end

end 

bucket.each do |sample, names|

    puts "#{sample}\t" + names.join("\t")

end