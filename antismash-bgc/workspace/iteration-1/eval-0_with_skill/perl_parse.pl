#!/usr/bin/perl
use strict;
use warnings;
use File::Find;
use File::Basename;

my $input_dir = "/mnt/cephfs/s2z2/SProject/02-meta/13-metabolism/claude/data/3-antismash";
my $output_dir = "/home/com4/.claude/skills/antismash-bgc/workspace/iteration-1/eval-0_with_skill/outputs";

my @files;
find(sub { push @files, $File::Find::name if /\.region\d+\.gbk$/ }, $input_dir);

my @records;
for my $f (@files) {
    open my $fh, '<', $f or next;
    my $content = do { local $/; <$fh> };
    close $fh;

    my $sample = (split /\//, $f)[-2];
    my $gbk_file = basename($f);
    my $record_id = ($content =~ /VERSION\s+(\S+)/) ? $1 : '';
    my $scaffold = (split /\./, $record_id)[0];

    my @products = $content =~ /^\s+\/product="([^"]+)"/gm;
    my $bgc_type = $products[0] // '';
    my $product_all = join '; ', @products;

    my ($category) = $content =~ /^\s+\/category="([^"]+)"/m;
    $category //= '';

    my ($start, $end) = $content =~ /^\s+region\s+(\d+)\.\.(\d+)/m;

    my $contig_edge = ($content =~ /^\s+\/contig_edge="True"/m) ? 1 : 0;

    my ($orig_start) = $content =~ /Orig\.\s+start\s+::\s+(\d+)/m;
    my ($orig_end) = $content =~ /Orig\.\s+end\s+::\s+(\d+)/m;

    my ($region_number) = $content =~ /^\s+\/region_number="([^"]+)"/m;
    my ($core_location) = $content =~ /^\s+\/core_location="([^"]+)"/m;

    push @records, {
        sample => $sample,
        gbk_file => $gbk_file,
        gbk_path => $f,
        record_id => $record_id,
        scaffold => $scaffold,
        bgc_type => $bgc_type,
        product_all => $product_all,
        category => $category,
        start => $start // 0,
        end => $end // 0,
        length => ($end // 0) - ($start // 0),
        orig_start => $orig_start // '',
        orig_end => $orig_end // '',
        contig_edge => $contig_edge,
        region_number => $region_number // '',
        core_location => $core_location // '',
    };
}

print "Parsed " . scalar(@records) . " BGCs\n";

# Category inference
my %cat_map = (
    'nrps' => 'NRPS', 'nrps-like' => 'NRPS',
    'terpene' => 'Terpene', 'terpene-precursor' => 'Terpene',
    'pks' => 'PKS', 't1pks' => 'PKS', 't2pks' => 'PKS', 't3pks' => 'PKS',
    'transatpks' => 'PKS', 'pks-like' => 'PKS',
    'ripp' => 'RiPP', 'ripp-like' => 'RiPP',
    'lanthipeptide' => 'RiPP', 'lanthipeptide-class-i' => 'RiPP',
    'lanthipeptide-class-ii' => 'RiPP', 'lanthipeptide-class-iii' => 'RiPP',
    'lanthipeptide-class-iv' => 'RiPP', 'lanthipeptide-class-v' => 'RiPP',
    'thiopeptide' => 'RiPP', 'lasso' => 'RiPP', 'bacteriocin' => 'RiPP',
    'ras-ripp' => 'RiPP', 'rre-containing' => 'RiPP',
    'azide-containing-RiPP' => 'RiPP', 'azole-containing-ripp' => 'RiPP',
    'siderophore' => 'Siderophore', 'ni-siderophore' => 'Siderophore',
    'glycopeptide' => 'Peptide', 'lipopeptide' => 'Peptide',
    'ectoine' => 'Peptide',
    'indole' => 'Indole', 'tryptophan' => 'Indole',
    'arylpolyene' => 'Other', 'hserlactone' => 'Other',
);

for my $r (@records) {
    if ($r->{category}) {
        my $k = lc $r->{category};
        $r->{category} = $cat_map{$k} // ucfirst($r->{category});
    } else {
        my $k = lc $r->{bgc_type};
        $r->{category} = $cat_map{$k} // 'Other';
    }
}

# Compute scores
my $total = scalar(@records);
my $max_len = 0;
for my $r (@records) { $max_len = $r->{length} if $r->{length} > $max_len; }
$max_len = 1 if $max_len == 0;

my %type_count;
for my $r (@records) { $type_count{$r->{bgc_type}}++; }

for my $r (@records) {
    my $rarity = 1 - ($type_count{$r->{bgc_type}} / $total);
    my $len_norm = $r->{length} / $max_len;
    my $is_complete = $r->{contig_edge} ? 0 : 1;
    my $bonus_ind = ($r->{bgc_type} =~ /pks|nrps/i) ? 1 : 0;
    my $bonus_hybrid = ($r->{bgc_type} =~ /hybrid/i) ? 1 : 0;
    $r->{score} = $is_complete * 3 + $len_norm * 4 + $rarity * 3 + $bonus_ind + $bonus_hybrid;
}

@records = sort { $b->{score} <=> $a->{score} } @records;

# Write summary CSV
open my $csv, '>', "$output_dir/bgc_summary.csv" or die "Cannot write: $!";
print $csv "sample,gbk_file,gbk_path,record_id,scaffold,bgc_type,product_all,category,start,end,length,orig_start,orig_end,contig_edge,region_number,core_location,score\n";
for my $r (@records) {
    print $csv join(',',
        $r->{sample}, $r->{gbk_file}, $r->{gbk_path}, $r->{record_id},
        $r->{scaffold}, $r->{bgc_type}, $r->{product_all}, $r->{category},
        $r->{start}, $r->{end}, $r->{length}, $r->{orig_start}, $r->{orig_end},
        $r->{contig_edge}, $r->{region_number}, $r->{core_location}, $r->{score}
    ) . "\n";
}
close $csv;

# Statistics
open my $stat, '>', "$output_dir/bgc_statistics.txt" or die "Cannot write: $!";
print $stat "Total BGCs: $total\n";
print $stat "Unique samples: " . (scalar keys %{{map {$_->{sample} => 1} @records}) . "\n";
print $stat "GBK files scanned: " . (scalar keys %{{map {$_->{gbk_file} => 1} @records}) . "\n";
print $stat "Unique BGC types: " . (scalar keys %type_count) . "\n";
print $stat "\n--- BGC Type Distribution ---\n";
for my $t (sort {$type_count{$b} <=> $type_count{$a}} keys %type_count) {
    my $pct = $type_count{$t} / $total * 100;
    print $stat "  $t: $type_count{$t} ($pct%)\n";
}
print $stat "\n--- Category Distribution ---\n";
my %cat_count;
for my $r (@records) { $cat_count{$r->{category}}++; }
for my $c (sort {$cat_count{$b} <=> $cat_count{$a}} keys %cat_count) {
    my $pct = $cat_count{$c} / $total * 100;
    print $stat "  $c: $cat_count{$c} ($pct%)\n";
}
my $n_complete = 0; my $n_partial = 0;
for my $r (@records) { $r->{contig_edge} ? $n_partial++ : $n_complete++; }
print $stat "\n--- Contig Edge Summary ---\n";
print $stat "  Complete (not on edge): $n_complete ($n_complete/$total*100%)\n";
print $stat "  Partial (on edge): $n_partial ($n_partial/$total*100%)\n";
print $stat "\n--- Length Statistics ---\n";
my @lengths = map {$_->{length}} @records;
@lengths = sort {$a <=> $b} @lengths;
my $mean = 0; $mean += $_ for @lengths; $mean /= scalar(@lengths);
my $median = $lengths[@lengths/2];
print $stat "  Mean BGC length: " . sprintf("%.0f", $mean) . " bp\n";
print $stat "  Median BGC length: " . sprintf("%.0f", $median) . " bp\n";
print $stat "  Max BGC length: $lengths[-1] bp\n";
print $stat "  Min BGC length: $lengths[0] bp\n";
close $stat;

print "Done!\n";
