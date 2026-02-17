#!/usr/bin/env perl
# -------------
# Alex Lomsadze
# 2025
# 
# Create the alighnmnet for varinat calling
# Map input sequence to representative profile
# -------------

use strict;
use warnings;

use Data::Dumper;

my $representative_file = shift;
my $input_file = shift;
my $tmp_file = shift;

my $verbose = 0;

#my $tool = "water";
my $tool = "needle";

my $command = "$tool -asequence $representative_file -bsequence $input_file -outfile $tmp_file ";
$command .= "-snucleotide1 -snucleotide2  -gapopen 10 -gapextend 1 -auto  -aformat fasta";

print $command ."\n" if $verbose;
system($command);

my $profile_length = FASTAsize( $representative_file );
print "# profile length: $profile_length\n" if $verbose;

my %output = ();

my ( $mapped, $mid ) = ParseFile( $tmp_file );

PrintOutput( $mapped, $profile_length, $mid );

# -------------
sub ParseFile
{
	my $fname = shift;

	my $a_name = '';
	my $b_name = '';
	my $a_seq = '';
	my $b_seq = '';
	
	print "# parsing file $fname\n" if $verbose;

	open( my $IN, $fname ) or die"error on open file $fname: $!\n";
	while(<$IN>)
	{
		next if /^\s*$/;

		if ( /^>\s*(\S+)/ )
		{
			if ( ! $a_name )
			{
				$a_name = $1;
			}
			else
			{
				$b_name = $1;
			}
		}
		else
		{
			chomp;

			if ( ! $b_name )
			{
				$a_seq .= $_;
			}
			else
			{
				$b_seq .= $_;
			}
		}
	}
	close $IN;

	if ( length($a_seq) != length($b_seq) )
		{ die; }

	my $str = GetMapped( $a_seq, $b_seq );

	return ( $str, $b_name );
}
# -------------
sub GetMapped
{
	my $aseq = shift;
	my $bseq = shift;

	my $seq = '';

	my $size = length($aseq);

	for( my $i = 0; $i < $size; $i += 1 )
	{
		my $char_a  = substr( $aseq, $i, 1 );
		my $char_b  = substr( $bseq, $i, 1 );

		if ( $char_a ne '-' )
		{
			$seq .= $char_b;
		}
	}

	return $seq;
}
# -------------
sub PrintOutput
{
	my $seq = shift;
	my $size = shift;
	my $id = shift;

	my $L_seq = substr( $seq, 0, $size );
	my $R_seq = substr( $seq, $size );

	if ( $R_seq =~ /[^-]/ )
	{
		for( my $i = 0; $i < $size; $i += 1 )
		{
			my $char_R = substr($R_seq, $i, 1);

			if ( $char_R ne '-' )
			{
				substr($L_seq, $i, 1) = $char_R;
			}
		}
	}

	print ">$id\n";
	print "$L_seq\n";
}
# -------------
sub Split
{
	my $line = shift;

	my %hh = ();

	chomp($line);

	$line =~ /\S+\s+(\d+)\s+(\S+)\s+(\d+)/;

	$hh{'L'} = $1;
	$hh{'seq'} = $2;
	$hh{'R'} = $3;
	$hh{'pos'} = $-[2];

	return %hh;
}
# -------------
sub FASTAsize
{
        my $fname = shift;

        my %h = ();
        my $id = '';

        open( my $IN, $fname) or die "error on open file $fname: $!\n";
        while(<$IN>)
        {
                next if /^#/;
                next if /^\s*$/;

                if ( /^>\s*(\S+)/ )
                {
                        $id = $1;

                        if ( exists $h{$id} )
                                { die "error, $id ID duplication found in input FASTA file $fname\n"; }
                }
                else
                {
                        my $seq = $_;
                        $seq =~ s/\s//g;
                        $seq = uc $seq;
                        $h{$id} .= $seq;
                }
        }
        close $IN;

	if (  scalar (keys %h) != 1 )
	{
		die "error, one FASTA record is expected in the file: $fname\n";
	}

	my $size = length($h{$id});
	$size = $size/2;

        return $size;
}
# -------------

