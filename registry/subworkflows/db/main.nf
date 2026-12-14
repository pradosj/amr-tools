nextflow.enable.types = true

include { CHECKM2_DB           } from './modules/checkm2/db'
include { AMRFINDERPLUS_UPDATE } from './modules/ann/amrfinderplus/update'
include { UNTAR                } from './modules/io/tar/untar.nf'
include { ORG_DB_BUILD         } from './subworkflows/org_db/main.nf'
include { isTarArchive         } from './subworkflows/input/main.nf'


// The databases of the pipelines (params.db): each one a folder (used when it exists, built otherwise), or a tar archive of
// its content (path or URL). Fields are nullable: the callers fall back to defaultDb().
record DbParams {
	checkm2: String?          // CheckM2 database (default: results/db/checkm2)
	org_db: String?           // orgfinder database (default: results/db/org_db)
	amrfinderplus: String?    // AMRFinderPlus database (default: results/db/amrfinderplus)
}

// A database of a DB_* workflow: its name (checkm2, org_db, amrfinderplus), its folder, and whether it was built by this run
// (to publish as db/<name> by the pipelines; an existing folder or an extracted archive is not published)
record DbPath {
	name: String
	dir: Path
	built: Boolean
}


// The default location of a database: results/db/<name>, where the pipelines publish the databases they build (with the
// default output folder results), so that the next runs find them
def defaultDb(name: String) -> String {
	return "results/db/${name}"
}


// CheckM2 database: the folder db when it exists (built otherwise, by `checkm2 database --download`), or the content of the
// tar archive db (path or URL); null when db is null (database not needed)
workflow DB_CHECKM2 {
	take:
	db: String?

	main:
	def db_ch: Value<DbPath?> = channel.value(null)
	if (db && isTarArchive(db)) {
		db_ch = UNTAR(channel.value(record(archive: file(db), dir_name: 'checkm2')))
			.map({ d -> record(name: 'checkm2', dir: d, built: false) })
	} else if (db && file(db).exists()) {
		db_ch = channel.value(record(name: 'checkm2', dir: file(db), built: false))
	} else if (db) {
		db_ch = CHECKM2_DB('checkm2').map({ d -> record(name: 'checkm2', dir: d, built: true) })
	}

	emit:
	path: Value<DbPath?> = db_ch    // the database (null when db is null)
}

// orgfinder database (reference genomes and their taxonomy): the folder db when it exists (built otherwise, by ORG_DB_BUILD),
// or the content of the tar archive db (path or URL); null when db is null (database not needed)
workflow DB_ORGFINDER {
	take:
	db: String?

	main:
	def db_ch: Value<DbPath?> = channel.value(null)
	if (db && isTarArchive(db)) {
		db_ch = UNTAR(channel.value(record(archive: file(db), dir_name: 'org_db')))
			.map({ d -> record(name: 'org_db', dir: d, built: false) })
	} else if (db && file(db).exists()) {
		db_ch = channel.value(record(name: 'org_db', dir: file(db), built: false))
	} else if (db) {
		db_ch = ORG_DB_BUILD().map({ d -> record(name: 'org_db', dir: d.dir, built: true) })
	}

	emit:
	path: Value<DbPath?> = db_ch    // the database (null when db is null)
}

// AMRFinderPlus database: the folder db when it exists (built otherwise, by `amrfinder_update`), or the content of the tar
// archive db (path or URL); null when db is null (database not needed)
workflow DB_AMRFINDER {
	take:
	db: String?

	main:
	def db_ch: Value<DbPath?> = channel.value(null)
	if (db && isTarArchive(db)) {
		db_ch = UNTAR(channel.value(record(archive: file(db), dir_name: 'amrfinderplus')))
			.map({ d -> record(name: 'amrfinderplus', dir: d, built: false) })
	} else if (db && file(db).exists()) {
		db_ch = channel.value(record(name: 'amrfinderplus', dir: file(db), built: false))
	} else if (db) {
		db_ch = AMRFINDERPLUS_UPDATE('amrfinderplus').map({ d -> record(name: 'amrfinderplus', dir: d, built: true) })
	}

	emit:
	path: Value<DbPath?> = db_ch    // the database (null when db is null)
}
