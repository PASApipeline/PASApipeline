#!/usr/bin/env perl
# CDS phase round trip through GFF3_utils (issue #226). Adapted from PR #346 by Won C. Yim (wyim-pgl);
# the last case (a numeric phase on exon rows, which must be ignored) was added here.
use FindBin;
use lib "$FindBin::Bin/../PerlLib";
use strict;
use warnings;
use File::Temp qw(tempfile);
use GFF3_utils;
use Test::More;

# Index and export real Gene_obj instances. Include a split codon on either strand.
my ($fh, $gff3) = tempfile(SUFFIX => '.gff3', UNLINK => 1);
my %want;
for my $strand ('+', '-') {
    for my $case ([[0, 2, 1], '.'], [[1, '.', 2], '.'], [['.', '.', '.'], '.'], [[0, 2, 1], '1']) {
        my ($phases, $exon_phase) = @$case;
        my $id = 't' . (1 + keys %want);
        $want{$id} = $phases;
        print $fh join("\t", 'seq', 'test', 'gene', 1, 24, '.', $strand, '.', "ID=g$id"), "\n";
        print $fh join("\t", 'seq', 'test', 'mRNA', 1, 24, '.', $strand, '.', "ID=$id;Parent=g$id"), "\n";
        for my $i (0..2) {
            my $start = 1 + 10 * ($strand eq '+' ? $i : 2 - $i);
            for my $type ($exon_phase eq '.' ? ('exon', 'CDS') : ('CDS', 'exon')) {  # exon rows after CDS rows
                my $phase = $type eq 'CDS' ? $phases->[$i] : $exon_phase;
                print $fh join("\t", 'seq', 'test', $type, $start, $start + 3,
                               '.', $strand, $phase, "ID=$type$id$i;Parent=$id"), "\n";
            }
        }
    }
}
close $fh or die $!;

sub gff_phases {
    my ($model) = @_;
    my @cds = map { [split /\t/] } grep { /\tCDS\t/ } split /\n/, $model->to_GFF3_format();
    @cds = sort { $a->[3] <=> $b->[3] } @cds;
    @cds = reverse @cds if $model->get_orientation eq '-';
    return [map { $_->[7] } @cds];
}

my %genes;
GFF3_utils::index_GFF3_gene_objs($gff3, \%genes);
is(scalar keys %genes, scalar keys %want, 'all test models loaded');
for my $id (sort keys %want) {
    my $model = $genes{"g$id"};
    is_deeply(gff_phases($model), $want{$id}, "$id retains input CDS phases");
    my $genome = 'ATGANNNNNNAACCNNNNNNCTAA';
    if ($model->get_orientation eq '-') {
        $genome = reverse $genome;
        $genome =~ tr/ACGT/TGCA/;
    }
    $model->set_CDS_phases(\$genome);
    is_deeply(gff_phases($model), [0, 2, 1], "$id emits calculated CDS phases");
}
done_testing;
