#!/usr/bin/env ruby
# == NAME
# script.rb
#
# == AUTHOR
#  Marc Hoeppner, mphoeppner@gmail.com

require 'optparse'
require 'ostruct'
require 'epitracker'
require 'bio'
require 'progressbar'

### Get the script arguments and open relevant files
options = OpenStruct.new()
opts = OptionParser.new()
opts.on("-s","--schema", "=SCHEMA","The schema to use") {|argument| options.schema = argument }
opts.on("-d","--db", "=DB","Path to db file") {|argument| options.db = argument }
opts.on("-o","--outfile", "=OUTFILE","Output file") {|argument| options.outfile = argument }
opts.on("-h","--help","Display the usage information") {
    puts opts
    exit
}

BELLA_VERSION="1.0.1"
WD = Dir.getwd

opts.parse! 

options.db ? db_file = options.db : db_file = "/work_syn/ngs/projects/epitracker/db/development.sqlite3"

Epitracker::DBConnection.connect({database: db_file})

schema = Epitracker::CgmlstSchema.find_by_name(options.schema)
organism = schema.organism
samples = organism.samples

assemblies_only = []
   
wd = Dir.getwd

if !schema
    warn "Not a valid schema, exiting..."
    exit
end

command = [
    "nextflow run marchoeppner/bella -profile lsh -r #{BELLA_VERSION}"
]

####################################
# Dump FASTA file for samples without
# cgMLST profile for this schema
####################################

samples.each do |sample|
    assembly = sample.assemblies.first

    valid_profiles = assembly.cgmlst_profiles.select {|c| c.cgmlst_schema_id == schema.id }

    if valid_profiles.empty?
        assemblies_only << sample
    end

end

if !assemblies_only.empty?

    pg = ProgressBar.create(:title => "Assemblies", :total => assemblies_only.length)

    s = File.new("assemblies.tsv", "w+")
    s.puts "sample\tassembly"

    assemblies_only.each do |sample|

        pg.increment

        assembly = sample.assemblies.first

        if assembly.assembly_info.qc == "fail"
            warn "Skipping #{sample.name} due to QC failure"
            next
        end

        text = assembly.fasta_unzip
    
        f = File.new("#{sample.name}.fasta", "w+")
        f.puts text
        f.close

        s.puts "#{sample.name}\t#{wd}/#{sample.name}.fasta"
    end

    s.close

    pg.finish

    command.append("--input #{WD}/assemblies.tsv")
end


#################################
# Dump pre-computed allele profiles
#################################

profiles = schema.cgmlst_profiles

if !profiles.empty?

    s = File.new("profiles.tsv", "w+")
    s.puts "sample\tprofile"

    pg = ProgressBar.create(:title => "Profiles", :total => profiles.length)

    profiles.each do |profile|

        pg.increment

        sample = profile.assembly.sample

        if profile.assembly.assembly_info.qc == "fail"
            warn "Skipping sample #{sample.name} due to QC failure"
            next
        end

        text =  Zlib.inflate(Base64.decode64(profile.profile))
    
        f = File.new("#{sample.name}.tsv", "w+")
        f.puts text
        f.close

        s.puts "#{sample.name}\t#{wd}/#{sample.name}.tsv"

    end

    s.close

    pg.finish

    command.append("--alleles #{WD}/profiles.tsv")

end

###############################
# Dump existing nomenclature
# for all active partitions
###############################

partitions = schema.cgmlst_partitions
current_analysis = schema.cluster_analyses.last

if partitions.empty?
    warn "No partitions configured for this schema, exiting..."
    exit
end

if current_analysis
    schema = Epitracker::CgmlstSchema.find_by_name(options.schema)

    profiles = schema.cgmlst_profiles

    partitions = schema.cgmlst_partitions.sort_by {|part| part.distance.to_i }
    current_analysis = schema.cluster_analyses.last

    if partitions.empty?
        warn "No partitions configured for this schema, exiting..."
        exit
    end

    s = File.new("nomenclature.tsv", "w+")

    s.puts "sequence\t" + partitions.map {|part| part.partition.downcase }.join("\t")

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
        s.puts "#{sample}\t" + names.join("\t")
    end

    s.close

    command.append("--nomenclature #{WD}/nomenclature.tsv")
    
end

command.append("--species #{organism.genus.downcase} --efsa --run_name Run")

f = File.new("run.sh", "w+")
f.puts command.join(" ")
f.close