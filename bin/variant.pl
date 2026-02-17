#!/usr/bin/env perl
# --------------------
# Alex Lomsadze
# GaTech
# Last update: 2025
#
# Assign variant
#
# Input
#    file with sequencses in FASTA format
#    file with 2 column table: FASTA-ID HPV-type
#
# Output
#    varinat label for each sequence and probabilities
# --------------------

use strict;
use warnings;

use Getopt::Long qw( GetOptions );
use FindBin qw( $Bin );
use Cwd qw( cwd );
use File::Temp qw( tempdir );
use Data::Dumper;

my $seq_in = '';
my $tbl_in = '';
my $out = '';
my $verbose = 0;
my $debug = 0;
my $tmpf = '';

my $mod_table = "$Bin/mod/models.tbl";

my $current_seq_fname = "sequence.fasta";
my $two_seq_map_fname = "alighn.out";
my $mapped_seq_fname  = "mapped.fasta";
my $current_vp_fname  = "vp.out"; 

# --------------------
Usage() if ( @ARGV < 1 );
ParseCMD();
CheckBeforeRun();
# --------------------

my %mod_tbl = LoadModTable($mod_table);
my %tbl = LoadTable($tbl_in);
%tbl = SelectIdsWithMod( \%tbl, \%mod_tbl ); 

my %seq = LoadFasta($seq_in);

$tmpf = SetTMPfolder($tmpf);
chdir $tmpf;
my %prediction = PredictVariant( \%tbl, \%seq );

Report(\%prediction, $out);


# --------------------
sub Report
{
	my $ref = shift;
	my $fname = shift;

	open( my $OUT, ">", "../$fname" ) or die "error on open file $fname: $!\n";
	foreach my $id (sort keys %{$ref})
	{
		print $OUT $ref->{$id};
	}
	close $OUT;
}
# --------------------
sub SaveSequence
{
	my $id = shift;
	my $seq = shift;
	my $fname = shift;

	open( my $OUT, ">", $fname ) or die "error on open file $fname: $!\n";
	print $OUT ">$id\n";
	print $OUT "$seq\n";
	close $OUT;
}
# --------------------
sub PredictVariant
{
	my $tbl_ref = shift;
	my $seq_ref = shift;

	my %h = ();

	foreach my $id (keys %{$tbl_ref})
	{
		if ( ! exists $seq_ref->{$id} )
			{ die "error, sequence ID from input table has no matching sequence ID in input FASTA: $id\n"; }

		SaveSequence( $id, $seq_ref->{$id}, $current_seq_fname );

		my $representative_seq_fname = $mod_tbl{ $tbl_ref->{$id} }{'rseq'};

		if ($verbose)
		{
			print "mapping sequence $id to profile $tbl_ref->{$id}\n";
		}

		system( "$Bin/map2profile.pl $Bin/mod/$representative_seq_fname $current_seq_fname $two_seq_map_fname > $mapped_seq_fname" );

		if ($verbose)
		{
			print "predicting variant for seqeunce $id\n";
		}

		my $profile = $mod_tbl{ $tbl_ref->{$id} }{'mod'};

		system( "$Bin/call_variant_by_profile.pl --seq $mapped_seq_fname --mod $Bin/mod/$profile --out $current_vp_fname" );

		if ($verbose)
		{
			print "parsing output $id\n";
		}

		$h{$id} = LoadPrediction($current_vp_fname);
	}

	return %h;
}
# --------------------
sub LoadPrediction
{
	my $fname = shift;

	my $pred = '';

	open( my $IN, $fname ) or die "error on open file $fname: $!\n";
	while(<$IN>)
	{
		next if /^\s*$/;
		next if /^\s*#/;

		$pred .= $_;
	}
	close $IN;

	return $pred;
}
# --------------------
sub SelectIdsWithMod
{
	my $in_tbl_ref = shift;
	my $mod_tbl_ref = shift;

	my %h = ();

	foreach my $id (keys %{$in_tbl_ref})
	{
		my $type = $in_tbl_ref->{$id};

		if ( exists $mod_tbl_ref->{$type} )
		{
			$h{$id} = $type; 
		}
	}

	my $size = keys %h;

	if ( $size == 0 )
		{ die "stopped, no models for all input types\n"; }

	if ($verbose)
	{
		print "# $size records in the input have corresponding models.\n";
	}

	return %h;
}
# --------------------
sub LoadModTable
{
	my $fname = shift;

	my %h = ();

	open( my $IN, $fname ) or die "error on open file $fname: $!\n";
	while(<$IN>)
	{
		next if /^\s*$/;
		next if /^\s*#/;

		if ( /^(\S+)\s+(\S+)\s+(\S+)/ )
		{
			my $type = $1;
			my $mod  = $2;
			my $rseq = $3;

			if ( exists $h{$type} )
				{ die "error, type duplication found in reference table: $type\n"; }

			$h{$type}{'mod'} = $mod;
			$h{$type}{'rseq'} = $rseq
		}
	}
	close $IN;

	my $size = keys %h;

	if ( $size == 0 )
		{ die "error, reference table is empty\n"; }

	if ($debug)
	{
		print "# $size records in reference table $fname\n";
	}

	return %h;
}
# --------------------
sub LoadTable
{
	my $fname = shift;

	my %h = ();

	open( my $IN, $fname ) or die "error on open file $fname: $!\n";
	while(<$IN>)
	{
		next if /^\s*$/;
		next if /^\s*#/;

		if ( /^(\S+)\s+(\S+)/ )
		{
			my $id = $1;
			my $type = $2;

			if ( exists $h{$id} )
				{ print "warning, FASTA ID duplication found in input table: $id\n"; }

			$h{$id} = $type;
		}
		else
			{ die "error in file format $fname: $_"; }
	}
	close $IN;

	my $size = keys %h;

	if ( $size == 0 )
		{ die "error, input table is empty\n"; }

	if ($verbose)
	{
		print "# $size records in input table $fname\n"; 
	}

	return %h;
}
# --------------------
sub LoadFasta
{
	my $fname = shift;

	my %h = ();
	my $id = '';

	open( my $IN, $fname ) or die "error on open file $fname: $!\n";
	while(<$IN>)
	{
		next if /^\s*$/;
		next if /^\s*#/;

		if ( /^>/ )
		{
			if ( /^>\s*(\S+)/ )
			{
				$id = $1;

				if ( exists $h{$id} )
				{
					print "warning, FASTA ID duplication found in input FASTA: $id\n";
					$h{$id} = '';
				}
			}
			else
				{ die "error, FASTA ID is missing"; }
		}
		else
		{
			if ( ! $id )
				{ die "error, sequence without FASTA defline found"; }


			my $seq = $_;
			$seq =~ s/\s//g;
			$seq = uc $seq;

			if ( $seq !~ /^[ACGTN-]+$/ )
				{ die "error, unexpected letter found in the sequence: $seq\n"; }

			$h{$id} .= $seq;
		}
	}
	close $IN;

	my $size = keys %h;

	if ( $size == 0 )
		{ die "error, input FASTA file is empty\n"; }

	if ($verbose)
	{
		print "# $size records in input FASTA $fname\n";
	}

	return %h;
}
# --------------------
sub SetTMPfolder
{
	my $fname = shift;
	my $wdir = shift;

	if ( $fname )
	{
		if ( ! -d $fname )
		{
			mkdir $fname or die "error on create temporary folder $fname\n";
		}
		else
		{
			print "# reusing the existing folder $fname\n" if $verbose;
		}
	}
	else
	{
		$fname = CreateTmpWorkspace( $wdir, "tmp_" );
	}

	print "# tmp folder $fname\n" if $debug;

	return $fname;
}
# --------------------
sub CreateTmpWorkspace
{
	my $dir = shift;
	my $label = shift;

	my $tmpdir = tempdir( $label ."_XXXX", DIR => $dir );
	if ( ! -d  $tmpdir ) { die "error, temporary folder not found: $tmpdir\n"; }

	return $tmpdir;
}
# --------------------
sub CheckBeforeRun
{
	if( !$seq_in ) { die "error, the required file name is missing, option --seq\n"; }
	if( !$tbl_in ) { die "error, the required file name is missing, option --tbl\n"; }
	if( !$out )    { die "error, the required file name is missing, option --out\n"; }

	if (( $seq_in eq $out )or( $tbl_in eq $out ))
		{ die "error, output file name matches input files name.\n"; }

	print "# check before run ... done\n" if $debug;
}
# --------------------
sub ParseCMD
{
	my $opt_results = GetOptions
	(
		'seq=s'   => \$seq_in,
		'tbl=s'   => \$tbl_in,
		'out=s'   => \$out,
		'verbose' => \$verbose,
		'debug'   => \$debug,
		'tmp=s'   => \$tmpf,
	);

	if( !$opt_results ) { die "error on command line $0\n"; }
	if( @ARGV > 0 ) { die "error, unexpected argument found on the command line: @ARGV\n" };

	$verbose = 1 if $debug;
}
# --------------------
sub Usage
{
	print qq(# -------------------
Usage:  $0  --seq [file name]  --tbl [file name] --out [file name]
Required options:
  --seq [file name]  input sequence/s in FASTA format
  --tbl [file name]  genotyping table
  --out [file name]  output tables with assigned variant labels
Optional parameters:
   --tmp [folder name]  folder for temporary files
   --verbose
   --debug
);
}
# -------------------

