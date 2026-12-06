#!/usr/bin/env perl
use strict;
use warnings;
use Config;
use ExtUtils::CBuilder;
use ExtUtils::ParseXS;
use File::Path qw(make_path);

my ($source, $build, $lib, $kernel) = @ARGV;
die "PASA Rust overlap requires a 64-bit Perl IV and native quad pack\n"
    unless $Config{ivsize} == 8 && length(pack('q', 1)) == 8;
my $generated = "$build/Overlap.c";
ExtUtils::ParseXS::process_file(filename => "$source/Overlap.xs", output => $generated);
my $builder = ExtUtils::CBuilder->new;
my $wrapper = $builder->compile(source => $generated);
my $xs_dir = "$lib/auto/PASA/RustOverlap";
make_path($xs_dir);
$builder->link(module_name => 'PASA::RustOverlap', objects => [$wrapper, $kernel],
               lib_file => "$xs_dir/RustOverlap.$Config{dlext}");
