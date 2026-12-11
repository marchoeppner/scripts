#!/usr/bin/env ruby
# == NAME
# script.rb
#
# == AUTHOR
#  Marc Hoeppner, mphoeppner@gmail.com

require 'optparse'
require 'ostruct'
require 'date'
require 'epitracker'
require 'logger'
require 'fileutils'

def run_command(cmd)

    system(cmd)

end

def rollback_database(db, backup)
    command = "cp #{backup} #{db}"
    run_command(command)
end

### Get the script arguments and open relevant files
options = OpenStruct.new()
opts = OptionParser.new()
opts.on("-d","--db", "=DB","Path to db file") {|argument| options.db = argument }
opts.on("-h","--help","Display the usage information") {
    puts opts
    exit
}

opts.parse! 

options.db ? db_file = options.db : db_file = "/work_syn/ngs/projects/epitracker/db/development.sqlite3"

warn "EPITRACKER WRAPPER SUITE"
warn "Automatically load and cluster genome samples"
warn "============================================="
warn ""
log = Logger.new File.open('epitracker_wrapper.log', 'w+')
log.level = Logger::INFO

log.info "Connecting to database on #{db_file}..."

Epitracker::DBConnection.connect({database: db_file})

connection = Epitracker::DBConnection.lease_connection

if !connection
  log.warn "Could not connect to database!"
  abort
end

# list of prerequisites
BASEDIR = "/work_syn/ngs/projects/epitracker"
DATADIR = "/work_syn/ngs/analyses"
GABI_TO_EPITRACKER = "/home/mhoeppner/git/scripts/epitracker/gabi2epitracker.rb"
BELLA_TO_EPITRACKER = "/home/mhoeppner/git/scripts/epitracker/bella2epitracker.rb"
BELLA_VERSION = "1.0.1"
BELLA_CREATE_ANALYSIS = "/home/mhoeppner/git/scripts/epitracker/create_analysis.rb"
CLUSTER_TREES = "/home/mhoeppner/git/scripts/epitracker/cluster_trees.rb"

[BASEDIR, DATADIR, GABI_TO_EPITRACKER, BELLA_TO_EPITRACKER, BELLA_CREATE_ANALYSIS, CLUSTER_TREES].each do |prereq|
    if !File.exist?(prereq)
        log.warn "Failed to find dependency #{prereq}"
        abort "Missing critical dependency: #{prereq}"
    end
end

LOGDIR = Dir.getwd + "/logs"
FileUtils.mkdir_p(LOGDIR)
LOGFILE = "#{LOGDIR}/logs.txt"

log.info "Starting processing #{Dir.getwd}"

worksheet = []

# -------------------------------------------------
# Create a copy of the database so we can roll back
# any failed updates
# -------------------------------------------------
log.info "Performing a backup of the current database..."

backup_name = File.basename(db_file) + ".bak"
database_backup = Dir.getwd + "/backup/#{backup_name}"

FileUtils.mkdir_p("backup")
command = "cp #{db_file} backup/#{backup_name}"
system(command)

if File.exist?("backup/#{backup_name}")
    log.info "Backup complete!"
else
    log.error "Backup of database failed!"
end
# ------------------------------------------------
# Check if any of the existing GABI results are not yet in the database
# ------------------------------------------------

gabi_folders = Dir["#{DATADIR}/2612*_M*/gabi_1.5.0/*/results"].map {|f| File.expand_path(f)}

log.info "Checking GABI result folders for new samples"

gabi_folders.each do |path|

    basename = path.split("/")[-4]

    samples = Dir["#{path}/samples/*"].map {|f| File.basename(f)}
    
    is_processed = false

    # If any of the samples is already in the db, 
    # we assume the run has already been processed
    samples.each do |sample|
        next if is_processed
        db = Epitracker::Sample.find_by_name(sample)
        if db
            is_processed = true
        end
    end

    if !is_processed
        log.info "GABI run #{basename} not yet in database, adding to worksheet."        
        worksheet << path
    else
        log.info "GABI run #{basename} already in database, skipping."
    end

end

log.info "Compiled #{worksheet.length} new worksheet entries."

# ------------------------------------------------
# Load all the new samples into the database
# ------------------------------------------------

worksheet.each do |path|

    basename = path.split("/")[-4]
    command = "ruby #{GABI_TO_EPITRACKER} -i #{path} &>> #{LOGFILE}"
    
    log.info "Loading run #{basename} into database"

    begin 
        # Load the assemblies into the database    
        run_command(command)
    rescue => e
        log.error "Failed to load #{path} into database!\n#{e.inspect}"
        log.info "Rolling back the database..."
        rollback_database(db_file,backup_database)
        exit 1
    end

end

organisms = Epitracker::Organism.all

# ------------------------------------------------
# Check for each organism if a new Bella analysis is required
# ------------------------------------------------

# Track if a new cluster analysis is performed, requiring new cluster trees
new_trees = false

organisms.each do |o|

    log.info "Checking if we need to run a new cluster analysis for #{o.name}"

    default_schema = o.cgmlst_schemas.first
    latest_analysis = default_schema.cluster_analyses.last
    latest_sample = o.samples.last

    # Run Bella if the latest sample is newer than the latest analysis
    if !latest_analysis or latest_sample.created_at > latest_analysis.created_at

        new_trees = true

        log.info "Need to copmute a new cluster analysis for #{o.name}"
        
        this_date = Date.today.strftime("%F")
        run_dir = "#{BASEDIR}/#{o.name}/#{this_date}"
        analysis_dir = "#{run_dir}/data"
        
        FileUtils.mkdir_p(analysis_dir)
        
        Dir.chdir(run_dir) do |dir|

            log.info "Creating Bella analysis for schema #{default_schema.name}"

            Dir.chdir(analysis_dir) do |adir|
                command = "ruby #{BELLA_CREATE_ANALYSIS} -s #{default_schema.name} &> #{LOGFILE}"
                run_command(command)
            end

            log.info "Running Bella pipeline for #{default_schema.name}"
            # Execute the pipeline script generated by bella create analysis
            command = "bash data/run.sh &> #{LOGFILE}"

            begin
                run_command(command)
            rescue => e
                log.error "Failed to run Bella!\n#{e.inspect}"
                exit 1
            end

            log.info "Loading Bella results into database"

            command = "ruby #{BELLA_TO_EPITRACKER} -i results"

            begin
                run_command(command)
            rescue => e
                log.error "Failed to load Bella results into the database!\n#{e.inspect}"
                log.info "Rolling back the database..."
                rollback_database(db_file, backup_database)
                exit 1
            end
        end
    else
        log.info "No #{o.name} samples added after most recent analysis, nothing to do..."   
    end

end

if new_trees
    # Now built all the missing cluster trees
    log.info "Updating cluster trees..."
    command = "ruby #{CLUSTER_TREES} &>> #{LOGFILE}"
    run_command(command)
end