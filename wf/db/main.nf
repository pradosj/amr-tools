nextflow.enable.types = true

include { DB_CHECKM2; DB_ORGFINDER; DB_AMRFINDER} from './subworkflows/db/main.nf'
include { TAR                  } from './modules/io/tar/tar.nf'
include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'


// The databases to archive (params.db, the names set in nextflow.config): each one read from <prefix><name>, a folder (used
// when it exists, built otherwise) or a tar archive of its content (path or URL); by default the folders of the day,
// results/db/<date>/<name> (reused when the pipeline is run again the same day, built otherwise)
record DbParams {
	prefix: String?           // added before each database (default: results/db/<date>/, the folder of the day)
	checkm2: String?          // CheckM2 database (default: checkm2)
	org_db: String?           // orgfinder database (default: org_db)
	amrfinderplus: String?    // AMRFinderPlus database (default: amrfinderplus)
}

// Build the databases of the pipelines and a tar archive of each one, in a folder named by the date of the run (the start
// date of the workflow): db/<date>/<name>/ and db/<date>/<name>.tar.gz
params {
	db: DbParams    // the databases (set in nextflow.config: <db.prefix><db.name>, the prefix default being the folder of the day)
	archive: Boolean = true    // a tar archive of each database
}

workflow {
	main:
	validateParameters()
	log.info(paramsSummaryLog(workflow))

	// the prefix of the databases: by default the folder of the day (the same as in the output block)
	def prefix = params.db?.prefix != null ? params.db.prefix : "results/db/${workflow.start.toLocalDate()}/"    // '' (--db.prefix=): no prefix
	def checkm2_db = DB_CHECKM2("${prefix}${params.db?.checkm2}")
	def org_db = DB_ORGFINDER("${prefix}${params.db?.org_db}")
	def amrfinder_db = DB_AMRFINDER("${prefix}${params.db?.amrfinderplus}")
	def archive_ch = channel.empty()
	if (params.archive) {
		archive_ch = TAR(
			channel.empty()
				.mix(checkm2_db)
				.mix(org_db)
				.mix(amrfinder_db)
				.map({ d -> record(dir: d.dir, archive_name: "${d.name}.tar.gz") })
		)
	}

	publish:
	db = channel.empty().mix(checkm2_db).mix(org_db).mix(amrfinder_db).filter({ d -> d.built })    // the databases built by this run
	archive = archive_ch
}

output {
	db: Channel<Record> {
		mode "copy"
		path { r -> r.dir >> "db/${workflow.start.toLocalDate()}/${r.name}" }    // db/<date>/<name>: the databases built by this run
	}
	archive: Channel<Path> {
		mode "copy"
		path { x -> x >> "db/${workflow.start.toLocalDate()}/${x.name}" }    // db/<date>/<name>.tar.gz: the folder to upload, its URL to give as db.prefix (conf/db.config)
	}
}
