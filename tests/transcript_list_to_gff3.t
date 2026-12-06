#!/usr/bin/env perl
use strict;
use warnings;
use File::Temp qw(tempdir);
use FindBin;
use Test::More;

my $tmp = tempdir(CLEANUP => 1);
my $gff = "$tmp/input.gff3";
my $ids = "$tmp/ids.txt";
open(my $out, ">", $gff) or die $!;
print {$out} <<'GFF3';
##gff-version 3
chr1	test	gene	1	40	.	+	.	ID=g1
chr1	test	mRNA	1	20	.	+	.	ID=t1;Parent=g1
chr1	test	exon	1	8	.	+	.	ID=e1;Parent=t1
chr1	test	CDS	2	7	.	+	0	ID=c1;Parent=t1
chr1	test	exon	10	20	.	+	.	ID=shared;Parent=t1,t2
chr1	test	start_codon	2	4	.	+	0	Parent=c1
chr1	test	mRNA	5	30	.	+	.	ID=t2;Parent=g1
chr1	test	mRNA	50	70	.	-	.	ID=t3;Parent=g2
chr1	test	gene	50	70	.	-	.	ID=g2
GFF3
close $out;
open($out, ">", $ids) or die $!;
print {$out} "t1
";
close $out;

my $script = "$FindBin::Bin/../misc_utilities/transcript_list_to_gff3.pl";
sub run {
    my ($list, $file) = @_;
    open(my $fh, "-|", $^X, $script, $list, $file) or die $!;
    local $/;
    my $output = <$fh> // "";
    close $fh;
    return ($? >> 8, $output);
}

my ($status, $result) = run($ids, $gff);
is($status, 0, "one transcript ID is accepted");
is($result, <<'EXPECTED', "one transcript retains ordered ancestors and descendants");
##gff-version 3
chr1	test	gene	1	40	.	+	.	ID=g1
chr1	test	mRNA	1	20	.	+	.	ID=t1;Parent=g1
chr1	test	exon	1	8	.	+	.	ID=e1;Parent=t1
chr1	test	CDS	2	7	.	+	0	ID=c1;Parent=t1
chr1	test	exon	10	20	.	+	.	ID=shared;Parent=t1
chr1	test	start_codon	2	4	.	+	0	Parent=c1
EXPECTED

open($out, ">", $ids) or die $!;
print {$out} "t1
t2
";
close $out;
($status, $result) = run($ids, $gff);
is($status, 0, "multiple transcript IDs are accepted");
like($result, qr/ID=shared;Parent=t1,t2/, "shared child keeps both selected parents");
unlike($result, qr/ID=t3/, "unselected transcript is omitted");
unlike($result, qr/ID=g2/, "unselected ancestor is omitted");

open($out, ">", $ids) or die $!;
print {$out} "missing
";
close $out;
($status, $result) = run($ids, $gff);
isnt($status, 0, "unknown transcript ID fails");
is($result, "", "unknown transcript produces no partial GFF3 output");
done_testing;
