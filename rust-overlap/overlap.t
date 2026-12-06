#!/usr/bin/env perl
use strict;
use warnings;
use FindBin;
use lib "$FindBin::Bin/../PerlLib";
use Test::More;

open(my $source, '<', "$FindBin::Bin/../scripts/cDNA_annotation_comparer.dbi") or die $!;
my $comparer = do { local $/; <$source> };
ok($comparer =~ qr/if \(\$use_rust_overlap\) \{\s+require PASA::RustOverlap;/,
    'comparer loads Rust only when selected') or BAIL_OUT('missing opt-in integration');
my ($function) = $comparer =~ /^(sub model_overlaps_exon_segment \{.*?^\})/ms;
eval "$function; 1" or die $@;
require PASA::RustOverlap;

my (@exons, @visits);
sub get_latest_gene_models { push @visits, $_[1]; return bless(\@exons, 'Gene'); }
sub Gene::get_exons { @{$_[0]} }
sub Exon::get_coords { push @visits, $_[0]; return @{$_[0]} }

sub outcomes {
    my ($exons, $segments) = @_;
    @exons = map { bless($_, 'Exon') } @$exons;
    my @outcomes;
    for my $packed (undef, pack('q*', map { @$_ } @$segments)) {
        @visits = ();
        my $hit = model_overlaps_exon_segment(undef, { feat_name => 'g' }, $segments, $packed);
        push @outcomes, [$hit, [@visits]];
    }
    return @outcomes;
}

for my $case (
    ['empty exons', [], [[1, 100]], 0],
    ['empty segments', [[1, 2]], [], 0],
    ['touching reverse strand', [[12, 8], [50, 20]], [[8, 1]], 1],
    ['gap of one base', [[12, 8]], [[7, 1], [15, 13]], 0],
    ['large integers', [[9007199254740993, 9007199254740993]],
     [[9007199254740992, 9007199254740992]], 0],
) {
    my ($name, $exons, $segments, $hit) = @$case;
    my ($perl, $rust) = outcomes($exons, $segments);
    is($perl->[0], $hit, "$name Perl result");
    is_deeply($rust, $perl, "$name Rust result and visit order");
}
sub pairs { map { [int(rand(75)) - 35, int(rand(75)) - 35] } 1 .. int(rand(6)) }
srand(254);
my $differed = 0;
for (1 .. 1000) {
    my ($perl, $rust) = outcomes([pairs()], [pairs()]);
    $differed++ if $rust->[0] != $perl->[0] || "@{$rust->[1]}" ne "@{$perl->[1]}";
}
is($differed, 0, '1,000 seeded comparisons agree with Perl');
eval { PASA::RustOverlap::exon_overlaps("x", 1, 2) };
like($@, qr/Invalid length/, 'malformed buffer is rejected');
done_testing();
