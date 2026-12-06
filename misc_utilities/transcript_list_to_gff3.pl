#!/usr/bin/env perl
use strict;
use warnings;
use URI::Escape qw(uri_unescape);

my $usage = "usage: $0 transcript_ID_list GFF3_file\n" .
            "Read one mRNA/transcript ID per line and write its gene and descendant features in source order.\n";
my ($id_file, $gff_file) = @ARGV;
die $usage unless defined $id_file && defined $gff_file && @ARGV == 2;

sub attributes {
    my ($text) = @_;
    my %attrs;
    for my $item (split /;/, $text) {
        next unless length $item;
        my ($key, $value) = split /=/, $item, 2;
        next unless defined $value;
        $attrs{uri_unescape($key)} = uri_unescape($value);
    }
    return \%attrs;
}

sub feature_record {
    my ($line, $line_number) = @_;
    my @fields = split /\t/, $line, 9;
    die "Malformed GFF3 row at $gff_file line $line_number\n" unless @fields == 9;
    my $attrs = attributes($fields[8]);
    my $parents = defined $attrs->{Parent} ? [split /,/, $attrs->{Parent}] : [];
    return ($fields[2], $attrs->{ID}, $parents);
}

open my $ids_in, '<', $id_file or die "Cannot open $id_file: $!\n";
my %selected;
while (my $line = <$ids_in>) {
    chomp $line;
    $line =~ s/\r$//;
    $line =~ s/^\s+|\s+$//g;
    next unless length $line;
    next if $line =~ /^#/;
    my $id = uri_unescape($line);
    $selected{$id} = 1;
}
close $ids_in or die "Cannot close $id_file: $!\n";
die "No transcript IDs found in $id_file\n" unless %selected;

# Resolve requested transcripts and their parent/child relationships before writing.
open my $gff_in, '<', $gff_file or die "Cannot open $gff_file: $!\n";
my (%types, %parents_by_id, %children_by_parent);
my $line_number = 0;
while (my $line = <$gff_in>) {
    ++$line_number;
    next if $line =~ /^#/ || $line !~ /\w/;
    my $record = $line;
    $record =~ s/\r?\n\z//;
    my ($type, $id, $parents) = feature_record($record, $line_number);
    next unless defined $id;
    $id = uri_unescape($id);
    $types{$id}{$type} = 1;
    for my $parent (@$parents) {
        $parent = uri_unescape($parent);
        $parents_by_id{$id}{$parent} = 1;
        $children_by_parent{$parent}{$id} = 1;
    }
}
close $gff_in or die "Cannot close $gff_file: $!\n";

for my $id (sort keys %selected) {
    my $types = $types{$id} || {};
    die "Transcript ID '$id' is missing from $gff_file\n" unless %$types;
    die "ID '$id' is not an mRNA or transcript in $gff_file\n"
        unless $types->{mRNA} || $types->{transcript};
}

# Retain all descendants of each requested transcript and only its own ancestors.
my (%included, %ancestors);
my @todo = keys %selected;
%included = %selected;
while (@todo) {
    my $parent = pop @todo;
    for my $child (keys %{$children_by_parent{$parent} || {}}) {
        next if $included{$child}++;
        push @todo, $child;
    }
}
@todo = keys %selected;
while (@todo) {
    my $child = pop @todo;
    for my $parent (keys %{$parents_by_id{$child} || {}}) {
        next if $ancestors{$parent}++;
        push @todo, $parent;
    }
}

# The second pass preserves the original feature order and source text.
my $out_gff = \*STDOUT;
open $gff_in, '<', $gff_file or die "Cannot reopen $gff_file: $!\n";
$line_number = 0;
while (my $line = <$gff_in>) {
    ++$line_number;
    my $line_ending = $line =~ s/(\r?\n)\z// ? $1 : "";
    if ($line =~ /^##FASTA(?:\s|$)/) {
        print {$out_gff} $line, $line_ending or die "Error writing output: $!\n";
        while (my $fasta_line = <$gff_in>) {
            print {$out_gff} $fasta_line or die "Error writing output: $!\n";
        }
        last;
    }
    if ($line =~ /^#/ || $line !~ /\w/) {
        print {$out_gff} $line, $line_ending or die "Error writing output: $!\n";
        next;
    }
    my $record = $line;
    $record =~ s/\r?\n\z//;
    my ($type, $id, $parents) = feature_record($record, $line_number);
    my $decoded_id = defined $id ? uri_unescape($id) : undef;
    my @kept_parents = grep {
        my $parent = uri_unescape($_);
        $included{$parent} || $ancestors{$parent}
    } @$parents;
    my $selected_descendant_parent = grep { $included{uri_unescape($_)} } @$parents;
    next unless (defined $decoded_id && ($included{$decoded_id} || $ancestors{$decoded_id}))
             || $selected_descendant_parent;

    if (@$parents && @kept_parents != @$parents) {
        my @fields = split /\t/, $line, 9;
        my @attributes;
        for my $item (split /;/, $fields[8]) {
            if ($item =~ /^Parent=/) {
                $item = 'Parent=' . join(',', @kept_parents);
            }
            push @attributes, $item;
        }
        $fields[8] = join(';', @attributes);
        $line = join("\t", @fields);
    }
    print {$out_gff} $line, $line_ending or die "Error writing output: $!\n";
}
close $gff_in or die "Cannot close $gff_file: $!\n";
