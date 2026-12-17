# PASApipeline
PASA software

See [wiki](https://github.com/PASApipeline/PASApipeline/wiki) tab for documentation.

>**New: [PASA-XG](https://github.com/PASApipeline/PASA-XG)**, a rebuild of PASA for long reads and for transcript evidence of every generation (ESTs and cDNAs, Trinity/StringTie assemblies, PacBio and ONT). minimap2 aligns, [LRAA](https://github.com/MethodsDev/LongReadAlignmentAssembler) assembles and quantifies isoforms, [TransDecoder](https://pypi.org/project/pytransdecoder/) finds the coding regions, and PASA's annotation comparison and update logic runs on the result. It takes reads or alignments directly, with no MySQL or SQLite database. PASA-XG is new and still in active development; the Perl PASA pipeline documented here remains supported.


remaining to include in documentation:

1.  Defaults to SQLite. Users can override this by setting the DBI_DRIVER environment variable (see the DBI perldoc) to 'mysql' (if defaulting to SQLite is too bold for the next release, the default could be set the other way around, and SQLite chosen with DBI_DRIVER=SQLite).

2. The user instead sets a DATABASE parameter to either the name of the MySQL database, or the absolute pathname of the SQLite database.

3. When using SQLite, the $PASAHOME/pasa_conf/conf.txt file is optional (defaulting to ${PASAHOME}/pasa_conf/pasa.TEMPLATE for hooks) when SQLite is used. If it exists, it still will be used, and users can still override the pathname with PASACONF environment variable.
