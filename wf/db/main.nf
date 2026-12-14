nextflow.enable.types = true

include { DB_CHECKM2; DB_ORGFINDER; DB_AMRFINDER} from './subworkflows/db/main.nf'
include { TAR                  } from './modules/io/tar/tar.nf'
include { validateParameters; paramsSummaryLog } from 'plugin/nf-schema'


// The databases of the pipeline (params.db): each one a folder (used when it exists, built otherwise), or a tar archive of
// its content (path or URL). Fields are nullable: a partial override replaces the record, so the code falls back to the
// defaults (results/db/<name>).
record DbParams {
	checkm2: String?          // CheckM2 database (default: results/db/checkm2)
	org_db: String?           // orgfinder database (default: results/db/org_db)
	amrfinderplus: String?    // AMRFinderPlus database (default: results/db/amrfinderplus)
}

// Build the databases of the pipelines in the db/ output folder (checkm2/, org_db/, amrfinderplus/), and a tar archive of each
// one (db/<name>.tar.gz)
params {
	db: DbParams = record(checkm2: 'results/db/checkm2', org_db: 'results/db/org_db', amrfinderplus: 'results/db/amrfinderplus')    // the databases: only the missing folders are built
	archive: Boolean = true    // a tar archive of each database
}

workflow {
	main:
	validateParameters()
	log.info(paramsSummaryLog(workflow))

	def checkm2_db = DB_CHECKM2(params.db?.checkm2 ?: 'results/db/checkm2')
	def org_db = DB_ORGFINDER(params.db?.org_db ?: 'results/db/org_db')
	def amrfinder_db = DB_AMRFINDER(params.db?.amrfinderplus ?: 'results/db/amrfinderplus')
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
		path { r -> r.dir >> "db/${r.name}" }    // the default location of the databases of the pipelines (results/db/<name>)
	}
	archive: Channel<Path> {
		mode "copy"
		path { x -> x >> "db/${x.name}" }    // db/<name>.tar.gz: to give as --db.<name> to the pipelines (path or URL)
	}
}
