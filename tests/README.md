# PASApipeline regression tests

Run the issue regressions with the same Perl and dependencies used by PASA. These tests use a temporary directory and do not access a PASA database unless the test explicitly starts one locally.

    export PASAHOME="$PWD"
    export PERL5LIB="$PASAHOME/PerlLib"
    perl tests/gff3_phase_roundtrip.t
    python3 tests/platform_backports.py -v

The GFF3 phase test creates plus- and minus-strand transcripts with defined and missing CDS phases. It verifies that parsed features serialize with their input phases and that a fresh sequence-based phase calculation still works.

platform_backports.py verifies CSI support for large-coordinate BAM output, path lookup, and operation when an unprivileged hard stack limit prevents increasing the stack. It requires minimap2, samtools, slclust and FASTA36 on PATH.

The MySQL compatibility regression is separate. It starts a private, local-only temporary MySQL server and imports both PASA schemas.

    bash tests/mysql8.sh "$PASAHOME"

The transcript GFF3 extractor accepts one mRNA/transcript ID per input line, retains its ancestor models and descendants, filters shared child features to the selected parents, and preserves source order. It validates every selected ID before writing output.

    perl tests/transcript_list_to_gff3.t
    misc_utilities/transcript_list_to_gff3.pl transcript_ids.txt annotation.gff3 > selected.gff3
