nextflow.enable.types = true

include { CHECKM2_DB           } from './modules/checkm2/db'
include { AMRFINDERPLUS_UPDATE } from './modules/ann/amrfinderplus/update'
include { UNTAR                } from './modules/io/tar/untar.nf'
include { ORG_DB_BUILD         } from './subworkflows/org_db/main.nf'
include { isTarArchive         } from './subworkflows/input/main.nf'


// A database of a DB_* workflow: its name (checkm2, org_db, amrfinderplus), its folder, and how it was obtained by this run:
// built, or extracted from a tar archive (both false: an existing folder, used as is; the pipelines publish the databases
// built, and main.nf also the extracted ones, as db/<name>)
record DbPath {
	name: String
	dir: Path
	built: Boolean
	extracted: Boolean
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
			.map({ d -> record(name: 'checkm2', dir: d, built: false, extracted: true) })
	} else if (db && file(db).exists()) {
		db_ch = channel.value(record(name: 'checkm2', dir: file(db), built: false, extracted: false))
	} else if (db) {
		db_ch = CHECKM2_DB('checkm2').map({ d -> record(name: 'checkm2', dir: d, built: true, extracted: false) })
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
			.map({ d -> record(name: 'org_db', dir: d, built: false, extracted: true) })
	} else if (db && file(db).exists()) {
		db_ch = channel.value(record(name: 'org_db', dir: file(db), built: false, extracted: false))
	} else if (db) {
		db_ch = ORG_DB_BUILD().map({ d -> record(name: 'org_db', dir: d.dir, built: true, extracted: false) })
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
			.map({ d -> record(name: 'amrfinderplus', dir: d, built: false, extracted: true) })
	} else if (db && file(db).exists()) {
		db_ch = channel.value(record(name: 'amrfinderplus', dir: file(db), built: false, extracted: false))
	} else if (db) {
		db_ch = AMRFINDERPLUS_UPDATE('amrfinderplus').map({ d -> record(name: 'amrfinderplus', dir: d, built: true, extracted: false) })
	}

	emit:
	path: Value<DbPath?> = db_ch    // the database (null when db is null)
}
