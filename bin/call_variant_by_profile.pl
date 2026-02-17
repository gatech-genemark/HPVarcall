#!/usr/bin/env perl
# --------------------
# Alex Lomsadze
# GaTech
# Last update: 2025
#
# Predict variant using profiles
#
# Input
#    file with sequence/s in fast-MSA FASTA format
#    file with HPV profiles
#
# Output
#    varinat label for each sequence and probabilities
# --------------------

use strict;
use warnings;

use Getopt::Long qw( GetOptions );
use Data::Dumper;

# I/O
my $in = '';
my $mod = '';
my $out = '';

# test options
my $L = 0;
my $R = 1000000000000;
my $ci = 0; 

# developer options
my $verbose = 0;
my $debug = 0;

# TO DO:
#   - Add an option to reject the classification when the sequence is too diverged from any of the profiles.
#     Each profile may have information about the expected deviation from the profile.
#     The current code uses only informative profile positions.
#     Should a complete profile be used for rejection?
#

# --------------------
Usage() if ( @ARGV < 1 );
ParseCMD();
CheckBeforeRun();

if ( $R <= $ci )
{
	$ci = 0;
}
else
{
	$R -= $ci;
}

my %prof = LoadProfiles($mod);
CheckProfile(\%prof);

my @seq = LoadFasta($in);

my $report = '';
my $header = OutputHeader(\%prof);
$report .= $header;
print "# ". $header if $debug;

my @variants = sort (keys %{$prof{'variants'}});

foreach my $record (@seq)
{
	my %class = Classify( $record, \%prof );

	my $prediction = $record->{'id'} ."\t". $class{'best'};
	foreach my $label (@variants)
	{
		my $str = sprintf( "%.4f", $class{'pp'}{$label} );
		$prediction .= ("\t". $str);
	}
	$prediction .= "\n";

	print "# ". $prediction if $debug;
	$report .= $prediction;
}

Output( $report, $out );

# --------------------
sub Output
{
	my $text = shift;
	my $fname = shift;

	if ( ! $fname )
	{
		print $text;
	}	
	else
	{
		open( my $OUT, ">", $fname ) or die "error on open file $fname: $!\n";

		print $OUT $text;
		close $OUT;
	}

	print "# prediction ... done\n" if $debug;
}
# --------------------
sub OutputHeader
{
	my $mod = shift;

	my $str = "SeqID\tBestVariant";

	my @variants = sort (keys %{$mod->{'variants'}});
	foreach my $label (@variants)
	{
		$str .= ( "\tvariant ". $label );
	}
	$str .= "\n";

	return $str;
}
# --------------------
sub Classify
{
	my $record = shift;
	my $mod = shift;

	my %h = ();

	my @variants = keys %{$mod->{'variants'}};

	foreach my $label (@variants )
	{
		$h{'prob'}{$label} = $mod->{'prior'}{$label};
	}

	foreach my $pos (keys %{$mod->{'prob'}})
	{
		if ( !$ci)
		{
			next if $pos < $L;
			next if $pos > $R;
		}
		else
		{
			next if ( $pos > $R and $pos < $L );
		}

		my $base = substr( $record->{'seq'}, $pos-1, 1 );

		next if ( $base eq "-" );

		foreach my $label (@variants )
		{
			$h{'prob'}{$label} *= $mod->{'prob'}{$pos}{$label}{$base};
		}
	}

	my $sum = 0;

	foreach my $label (@variants )
	{
		$sum += $h{'prob'}{$label};
	}

	if (!$sum)
	{
		$sum = 1;
	}

	foreach my $label (@variants )
	{
		$h{'pp'}{$label} = $h{'prob'}{$label} / $sum;
	}

	my $best = '';
	my $bestP = 0;

	foreach my $label (@variants )
	{
		if ( $h{'pp'}{$label} > $bestP )
		{
			$best = $label;
			$bestP = $h{'pp'}{$label};
		}
		elsif ( $h{'pp'}{$label} == $bestP )
		{
			$best .= ( "_". $label );
		}
	}

	$h{'best'} = $best;

	return %h;
}
# --------------------
sub LoadFasta
{
	my $fname = shift;
	
	my @arr = ();

	my $i = -1;

	open( my $IN, $fname ) or die "error on open file $fname: $!\n";
	while(<$IN>)
	{
		next if /^\s*$/;

		if ( /^>\s*(\S+)\s*/ )
		{
			$i += 1;
			$arr[$i]->{'id'} = $1;
		}
		else
		{
			my $seq = $_;
			$seq =~ s/\s//g;
			$seq = uc $seq;

			$arr[$i]->{'seq'} .= $seq;
		}
	}
	close $IN;

	print "# sequnces in: ". (scalar @arr) ."\n" if $verbose;

	return @arr;
}
# --------------------
sub CheckProfile
{
	my $ref = shift;

	die "error, profile size is not set\n" if ( ! exists $ref->{'size'} or ! $ref->{'size'} );
	die "error, profile size is out of allowed range: exists $ref->{'size'}\n" if ( $ref->{'size'} < 2 or $ref->{'size'} > 20 );

	die "error, profile variants are not set\n" if ( ! exists $ref->{'variants'} );
	my @arr = keys %{$ref->{'variants'}};
	
	die "error, mismatch in profile size and number of variants\n" if ( $ref->{'size'} != (scalar @arr));
	
	foreach my $label (@arr)
	{
		die "error, prior is missing for variant $label\n" if ( ! exists $ref->{'prior'}{$label} );
	}

	die "error, probability section is missing\n" if ( ! exists $ref->{'prob'} );
	die "error, position section is missing\n" if ( scalar (keys %{$ref->{'prob'}}) == 0 );

	my @alpha = ( 'A', 'T', 'C', 'G', 'N' );

	foreach my $label (@arr)
	{
		foreach my $pos (keys %{$ref->{'prob'}})
		{
			die "error, probability section is missing at $pos for variant $label\n" if ( ! exists $ref->{'prob'}{$pos}{$label} );

			foreach my $base (@alpha)
			{
				die "error, probability is missing for $label $pos $base\n" if ( ! exists $ref->{'prob'}{$pos}{$label}{$base} );
				if ( $ref->{'prob'}{$pos}{$label}{$base} <= 0.0 or $ref->{'prob'}{$pos}{$label}{$base} > 1.0 )
				{
					die "error, probability is out of range $label $pos $base: $ref->{'prob'}{$pos}{$label}{$base}\n";
				}

#				print "$label $pos $base: $ref->{'prob'}{$pos}{$label}{$base}\n";
			}
		}
	}

	my %test_label = ();

	foreach my $pos (keys %{$ref->{'prob'}})
	{
		foreach my $label ( keys %{$ref->{'prob'}{$pos}} )
		{
			$test_label{ $label } += 1;
		}
	}

	if ( scalar (keys %test_label) != scalar @arr )
	{
		die "error, mismatch between numnber of variants and variants with probanbilities: ". (scalar (keys %test_label)) ." ". (scalar @arr) ."\n";
	}

	my $count = 0;

	foreach my $label (keys %test_label)
	{
		if ( $test_label{$label} > $count )
		{
			$count = $test_label{$label};
		}
	}

	foreach my $label (keys %test_label)
	{
		if ( $count != $test_label{$label} )
		{
			die "error, mismatch in number of positions with probabilities: $count $label\n";
		}
	}


	print "# profile testing ... done\n" if $debug;
}
# --------------------
sub LoadProfiles
{
	my $fname = shift;

	my %h = ();

	$h{'size'} = 0;

	open( my $IN, $fname ) or die "error on open file $fname: $!\n";
	while(<$IN>)
	{
		next if /^\s*$/;

		if ( /^#/ )
		{
			if ( /PROFILES\s+(\d+)\s+/ )
			{
				$h{'size'} = $1;

				s/\s+/ /g;

				my @arr = split(" ");

				if ( $h{'size'} + 3 != scalar @arr )
					{die "error in profile file, mismatch in the number of variants of PROFILES line: $fname\n";}

				for( my $i = 0; $i < $h{'size'}; $i += 1 )
				{
					my $label = $arr[3+$i];

					$h{'variants'}{$label} = '';

					if ( $label =~ /(\S+)\d+/ )
					{
						$h{'variants'}{$label} = $1;
					}
				}
			}
			elsif ( /PRIOR\s+(\S+)\s+(\S+)/ )
			{
				my $label = $1;
				my $p = $2;

				if ( exists $h{'variants'}{$label} )
				{
					$h{'prior'}{$label} = $p;
				}
				else
				{
					print "# warning, profile $label ignored\n" if $verbose;
				}
			}
			else
			{
				print "# warning, line from profile $fname ignored: $_" if $debug;
			}
		}
		else
		{
			s/\s+/\t/g;

			my @arr = split( '\t' );
			my $profiles_in_file = (scalar @arr)/12;

			for( my $i = 0; $i < $profiles_in_file; $i += 1 )
			{
				FillProfile( \%h, \@arr, 12*$i );
			}
		}
	}
	close $IN;

	return %h;
}
# --------------------
sub FillProfile
{
	my $target = shift;
	my $source = shift;
	my $i = shift;

	my $pos = $source->[$i];
	my $label = $source->[$i+1];

	if ( exists $target->{'prior'}{$label} )
	{
		foreach my $j (1..5)
		{
			my $base = $source->[$i + 2 + ($j-1)*2 ];
			my $prob = $source->[$i + 2 + ($j-1)*2 + 1];

			$target->{'prob'}{$pos}{$label}{$base} = $prob;
		}
	}
}
# --------------------
sub CheckBeforeRun
{
        if( !$in ) { die "error, the required file name is missing, option --seq\n"; }
        if( !$mod ) { die "error, the required file name is missing, option --mod\n"; }

        if (( $L > $R )or( $L < 0 )or( $R < 0)) { die "error, value is out of allowed range evalue: $L $R\n"; }

	print "# check before run ... done\n" if $debug;
}
# --------------------
sub ParseCMD
{
        my $opt_results = GetOptions
        (
                'seq=s'   => \$in,
                'mod=s'   => \$mod,
		'out=s'   => \$out,
                'L=i'     => \$L,
                'R=i'     => \$R,
		'ci=i'    => \$ci,
                'verbose' => \$verbose,
                'debug'   => \$debug,
        );

        if( !$opt_results ) { die "error on command line $0\n"; }
        if( @ARGV > 0 ) { die "error, unexpected argument found on the command line: @ARGV\n" };

        $verbose = 1 if $debug;
}
# --------------------
sub Usage
{
	print qq(# -------------------
Usage:  $0  --seq [file name]  --mod [file name] --out [file name]

Required options:

  --seq [file name]  input FASTA file with sequence alighned to profile
  --mod [file name]  virus profile
  --out [file name]  output file name

Test options:

  --L [pos]  predict varinat using only L..R fragment
  --R [pos]  
  --ci [pos] circle MSA at this position

Developer options:
   --verbose
   --debug
);
}
# -------------------

