#!/usr/bin/env perl
use strict;
use warnings;
use FindBin;
use Test::More;
use DBI;

open(my $source, '<', "$FindBin::Bin/../scripts/cDNA_annotation_comparer.dbi") or die $!;
my $comparer = do { local $/; <$source> };
my ($function) = $comparer =~ /^(sub status_link_lookup_sql \{.*?^\})/ms;
ok($function, 'comparer defines the shared status lookup') or BAIL_OUT('missing status lookup');
eval "$function; 1" or die $@;

my $dbh = DBI->connect('dbi:SQLite:dbname=:memory:', '', '',
    { RaiseError => 1, sqlite_allow_multiple_statements => 1 });
open(my $schema, '<', "$FindBin::Bin/../schema/cdna_alignment_sqliteschema") or die $!;
$dbh->do(do { local $/; <$schema> });
$dbh->do(q{INSERT INTO status_link (cdna_acc, compare_id, status_id, comment)
           VALUES ('a', 2, 19, 'different comparison'),
                  ('a', 1, 12, 'first match'), ('a', 1, 13, 'second match'),
                  ('b', 1, 14, 'different accession')});
my $lookup = status_link_lookup_sql($dbh);
my $plan = $dbh->selectall_arrayref("EXPLAIN QUERY PLAN $lookup", undef, 1, 'a');
like($plan->[0][-1], qr/USING INDEX status_link_acc_idx \(cdna_acc=\?\)/,
     'uses the accession index regardless of statistics');
is_deeply($dbh->selectrow_arrayref($lookup, undef, 1, 'a'),
    [2, undef, 12, 'first match'], 'first row for the matching comparison and accession');
is($dbh->selectrow_arrayref($lookup, undef, 1, 'absent'), undef, 'missing accession');
$dbh->do('DROP INDEX status_link_acc_idx');
$lookup = status_link_lookup_sql($dbh);
unlike($lookup, qr/INDEXED BY/, 'custom schema without the accession index uses the original query');
is_deeply($dbh->selectrow_arrayref($lookup, undef, 1, 'a'),
    [2, undef, 12, 'first match'], 'custom schema still finds a matching row');
done_testing();
