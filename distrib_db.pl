#!/usr/bin/perl -w 

# Compute the distributions/frequencies of atom pair interactions
#
# usage: distrib_db.pl [-options] list_of_SMILES.smi
#
# options: -<matrix_name>  override "atpairfrq" as matrix name 
#
# <matrix_name>.mtx  matrix files will be generated
$MNAME  = "atpairfrq"; 

$option = $ARGV[0] ;     # the first argument of the command line
$CLIST  = $ARGV[1] ;     # the second argument of the command line


if (substr($option,0,1) ne "-") {
  $CLIST = $option ;
}
else { # evaluate options
  $MNAME = substr($option,1) ; # override atpairfrq as matrix_name
}

if (-e "$CLIST") { print "list of SMILES $CLIST found\n" } 
  else { print "list of SMILES $CLIST not found\n" ; die }


open(INPU,$CLIST) or die "error opening $CLIST : $!\n"; 

$nhin = 0 ; # number of compounds
$dcount = 0 ;     # counter for dummy filenames in case no CID is specified

while(defined($i = <INPU>)) {
  @cols = split(/[\s\t]+/,$i); # split at spaces or tabs
  if (defined($cols[0])) {
    $nhin++ ;
#   $compnam[$nhin] = $cols[0] ;
  }
}

print "number of SMILES to be processed: $nhin\n" ;

close (INPU) or die "error closing $CLIST : $!\n";


$ntat   = 0 ; # sum of all atoms (atom types)
$nt12   = 0 ; # sum of all 1-2 relationships (bonds)
$nt123  = 0 ; # sum of all 1-2-3 relationsships (angles)
$nt1234 = 0 ; # sum of all 1-2-3-4 relationships (torsions)

# List of available atom types
# here: those from the MM+ force field plus defaults for each element
#
$t[0]   = "ZZ" ; # undefined atom type, not used

$t[1]   = "C4" ; # Csp3
$t[2]   = "C3" ; # Csp2 alkene
$t[3]   = "CO" ; # Csp2 carbonyl
$t[4]   = "C2" ; # Csp  alkyne and C=C=O
$t[5]   = "CP" ; # Csp3 cyclopropane
$t[6]   = "C+" ; # Carboniumion
$t[7]   = "CZ" ; # Csp2 cyclopropene
$t[8]   = "CA" ; # Csp2 aromatic
$t[9]   = "CB" ; # Csp3 cyclobutane
$t[10]  = "CC" ; # Csp2 cyclobutene
$t[11]  = "CD" ; # Csp2 cyclobutanone C=O
$t[12]  = "CE" ; # Csp2 cyclopropanone C=O

$t[13]  = "N3" ; # Nsp3 
$t[14]  = "N2" ; # Nsp2 amide
$t[15]  = "N1" ; # Nssp
$t[16]  = "NA" ; # N -N= azo, pyridine
$t[17]  = "NH" ; # Nsp3 ammonium 
$t[18]  = "NP" ; # Nsp2 pyrrole
$t[19]  = "NB" ; # N -N=N-O azoxy
$t[20]  = "NZ" ; # N azide central N
$t[21]  = "NO" ; # N NO2 nitro
$t[22]  = "NC" ; # N =N- imine, oxime

$t[23]  = "O2" ; # O C-O-H, C-O-C
$t[24]  = "O1" ; # O =O carbonyl
$t[25]  = "OF" ; # Osp2 furan 
$t[26]  = "OC" ; # O carboxylate 
$t[27]  = "OE" ; # O epoxy
$t[28]  = "ON" ; # O amine oxide 

$t[29]  = "B3" ; # B trigonal  
$t[30]  = "B4" ; # B tetragonal

$t[31]  = "SI" ; # Si silicon

$t[32]  = "P" ;  # P >P- phosphine
$t[33]  = "P5" ; # P (V)

$t[34]  = "S2" ; # S -S- sulfide
$t[35]  = "S+" ; # S+ >S+ Sulfonium
$t[36]  = "SO" ; # S >S=O sulfoxide
$t[37]  = "S4" ; # S >SO2 sulfone
$t[38]  = "SA" ; # Ssp2 thiophene

$t[39]  = "F"  ; # F 
$t[40]  = "CL" ; # Cl
$t[41]  = "BR" ; # Br
$t[42]  = "I"  ; # I

$t[43]  = "H"  ; # hydrogen attached to C,B,Si,P,S
$t[44]  = "HO" ; # alcoholic
$t[45]  = "HN" ; # nonplanar amide
$t[46]  = "HV" ; # planar amide and enol oxygen C=C-OH
$t[47]  = "HB" ; # ammonium, tetravalent nitrogen 
$t[48]  = "HX" ; # carboxyl C(=O)OH 

$maxt = 48 ; # maximum number of atom types (index 0 is used)

$maxth = 38 ; # number without hydrogens and halogens as they cannot 
#               occur as middle atoms in angles and torsions

$maxt2 = $maxt * $maxt ;
$maxt3 = $maxt2 * $maxt ;

# Corresponding valences of the atom types
#

$val[0]  = 1 ; # not used
$val[1]  = 4 ; # Csp3 
$val[2]  = 3 ; # Csp2
$val[3]  = 3 ; # Csp2
$val[4]  = 2 ; # Csp  
$val[5]  = 4 ; # Csp3
$val[6]  = 3 ; # carbo cation
$val[7]  = 3 ; # Csp2
$val[8]  = 4 ; # Csp3
$val[9]  = 3 ; # Csp2
$val[10] = 3 ; # Csp2
$val[11] = 3 ; # Csp2
$val[12] = 3 ; # Csp2
$val[13] = 3 ; # Nsp3 N3
$val[14] = 2 ; # Nsp2 N2
$val[15] = 2 ; # Nsp2 N1
$val[16] = 2 ; # Nsp2 NA
$val[17] = 4 ; # Nsp3 ammonium NH
$val[18] = 3 ; # Nsp2 pyrrole NP
$val[19] = 2 ; # N -N=N-O NB azoxy middle N
$val[20] = 2 ; # N  NZ azide central N
$val[21] = 3 ; # N  NO NO2 nitro
$val[22] = 2 ; # N  NC =N- imine, oxime
$val[23] = 2 ; # O2 
$val[24] = 1 ; # O1 carbonyl oxygen 
$val[25] = 2 ; # OF Osp2 furan 
$val[26] = 1 ; # OC carboxylate 
$val[27] = 2 ; # OE epoxy 
$val[28] = 1 ; # ON amide oxide 
$val[29] = 3 ; # B3 trigonal 
$val[30] = 4 ; # B4 tetragonal 
$val[31] = 4 ; # SI silicon 
$val[32] = 3 ; # P >P- phosphine 
$val[33] = 4 ; # P5 (V)
$val[34] = 2 ; # S2 sulfide
$val[35] = 3 ; # S+ >S+ sulfonium  
$val[36] = 3 ; # SO >S=O sulfoxide
$val[37] = 4 ; # S4 >SO2 sulfon 
$val[38] = 2 ; # SA Ssp2 thiophene 
$val[39] = 1 ; # F 
$val[40] = 1 ; # Cl
$val[41] = 1 ; # Br
$val[42] = 1 ; # I
$val[43] = 1 ; # H attached to C,B,Si,P,S 
$val[44] = 1 ; # HO alcoholic
$val[45] = 1 ; # HN nonplanar amide
$val[46] = 1 ; # HV planar amide and enol oxygen C=C-OH
$val[47] = 1 ; # HB ammonium, tetravalent nitrogen
$val[48] = 1 ; # HX carboxyl C(=O)OH


# check if designated matrix files already exist 
#
for ($i=0 ; $i <= 3 ; $i++) {
  $ssum[$i] = 0 ;
  $tnam = $MNAME.$i.'.txt' ;
# print "$tnam \n" ;
  if (-e "$tnam") {
    print "matrix $tnam already exists ! aborting\n" ;
    die ;
  }
}

# initialize occurence lists and matrices
#

for ($i=1; $i <= $maxt; $i++) {
  $ocp[$i] = 0 ;        # occurrency of atom type p
  for ($j=$i; $j <= $maxt; $j++) { # j>=i
    $dij = ($i-1) * $maxt + $j ; # index ij
    $oc12[$dij] = 0 ; # occurrency of 1-2 relationship (bond)
    $s12[$dij]  = 0 ; # similarity matrix/list
  }
}

for ($i=1; $i <= $maxt; $i++) {
  for ($j=1; $j <= $maxth; $j++) { 
    for ($k=$i; $k <= $maxt; $k++) { # k>=i
      $dijk = ($i-1) * $maxt + ($j-1) * $maxt2 + $k ; # index ijk
      $oc123[$dijk] = 0 ; # occurrency of 1-2-3 relationship (angle)
      $s123[$dijk]  = 0 ;   
    }
  }
}

for ($i=1; $i <= $maxt; $i++) { # ijkl = lkji, l>=i
  for ($j=1; $j <= $maxth; $j++) { 
    for ($k=1; $k <= $maxth; $k++) {
      for ($l=$i; $l <= $maxt; $l++) { 
        $dijkl = ($i-1) * $maxt + ($j-1) * $maxt2 + ($k-1) * $maxt3 + $l ; # index ijkl
        $oc1234[$dijkl] = 0 ; # occurrency of 1-2-3-4 relationship (torsion)
        $s1234[$dijkl] = 0 ;  
      }
    }
  }
}


$nhin   = 0 ; # number of compounds
$dcount = 0 ; # counter for dummy filenames in case no CID is specified

open(INPU,$CLIST) or die "error opening $CLIST : $!\n"; 

while(defined($i = <INPU>)) {
  @cols = split(/[\s\t]+/,$i); # split at spaces or tabs
  if (defined($cols[0])) {
    $nhin++ ;
    $smilesstr = $cols[0] ; # SMILES string
  }

# proccess SMILES 

# print "$smilesstr\n" ;

  smi2hin();
# 
# returns
# $nat         # number of atoms
# $el[$nat]    # element of atom $nat
# $t0[$nat]    # assigned atom type  of atom $nat
# $nn[$nat]    # number of neighbours of atom $nat
# $nb[$nat][$nn[$nat]] # neighbor matrix of atom $nat

# debug
# for ($uu=1; $uu<=$nat; $uu++) {
# print "$uu $el[$uu] $t0[$uu] $nn[$uu] ";
# if ($nn[$uu] > 0) {
#   for ($vv=1; $vv<=$nn[$uu]; $vv++) {
#     print " $nb[$uu][$vv]" ;
#   }
# }
# print "\n" ;
#}

  $ntat = $ntat + $nat ; # count of all atom over all SMILES

  for ($kk=1; $kk<=$nat; $kk++) { # loop over all atoms 
    if ($t0[$kk] eq "**") { # unassigned atom types
      if ($el[$kk] eq "H")  { $t0[$kk] = "H" }
      if ($el[$kk] eq "C")  { $t0[$kk] = "C4" }
      if ($el[$kk] eq "N")  { $t0[$kk] = "N3" }
      if ($el[$kk] eq "O")  { $t0[$kk] = "O2" }
      if ($el[$kk] eq "P")  { $t0[$kk] = "P5" }
      if ($el[$kk] eq "S")  { $t0[$kk] = "S2" }
      if ($el[$kk] eq "B")  { $t0[$kk] = "B3" }
      if ($el[$kk] eq "F")  { $t0[$kk] = "F" }
      if ($el[$kk] eq "Cl") { $t0[$kk] = "CL" }
      if ($el[$kk] eq "Br") { $t0[$kk] = "BR" }
      if ($el[$kk] eq "I")  { $t0[$kk] = "I" }
      if ($el[$kk] eq "Si") { $t0[$kk] = "SI" }
    }
    $tt[$kk] = 0 ; # numeric atom type
  
    for ($k=0; $k<=$maxt; $k++) {
      if ($t0[$kk] eq $t[$k]) {
        $ocp[$k]++ ; # count of atom types 
        $tt[$kk] = $k ;
	next ;
      }
    }

#   print "tt[$kk] $tt[$kk]\n" ;

    if ($nn[$kk] == 0) {
      $nb[$kk][1] = 0 ;
    }
#   else {
#     for ($k=1 ; $k <= $nn[$nat]; $k++) {
#       $nb[$nat][$k] = $cols[9+2*$k] ; # neighbour matrix of atom $nat
#     }
#   }
  }

# determine occupancies and frequencies

    for ($j=1 ; $j <= $nat; $j++) {
      if ($tt[$j] != 0) {   
        if ($nn[$j] > 0) {
          for ($kk=1 ; $kk <= $nn[$j] ; $kk++) {
            $q1 = $nb[$j][$kk] ; # first neighbour of atom i (bond)
            if ($tt[$q1] != 0 && $q1 != $j) {
              if ($tt[$j] <= $tt[$q1]) {
                $dij = ($tt[$j]-1) * $maxt + $tt[$q1] ; # j>=i
              }
              else {
                $dij = ($tt[$q1]-1) * $maxt + $tt[$j] ; # i>j
              }
              $oc12[$dij]++ ; # ij != ji
              $nt12++ ;
            } 
            if ($nn[$q1] != 0 && $q1 != $j) {
              for ($ll=1 ; $ll <= $nn[$q1] ; $ll++) {
                $q2 = $nb[$q1][$ll] ; # second neighbour of atom i (angle)
  	        if ($tt[$q2] != 0 && $q2 != $j && $q2 != $q1) {
                  if ($tt[$j] <= $tt[$q2]) { 
                    $dijk = ($tt[$j]-1)*$maxt + ($tt[$q1]-1)*$maxt2 + $tt[$q2] ; # k>=i
                  }
                  else {
                    $dijk = ($tt[$q2]-1)*$maxt + ($tt[$q1]-1)*$maxt2 + $tt[$j] ; # i>k
                  }
                  $oc123[$dijk]++ ;
                  $nt123++ ;
                }
                if ($nn[$q2] != 0 && $q2 != $j) {
                  for ($mm=1 ; $mm <= $nn[$q2] ; $mm++) {
                    $q3 = $nb[$q2][$mm] ; # third neighbour of atom i (torsion)
                    if ($tt[$q3] != 0 && $q3 != $q1) {
                      if ($tt[$j] <= $tt[$q3]) { 
                        $dijkl = ($tt[$j]-1)*$maxt + ($tt[$q1]-1)*$maxt2 + ($tt[$q2]-1)*$maxt3 + $tt[$q3] ; # l>=i ijkl
                      }
                      else {
                        $dijkl = ($tt[$q3]-1)*$maxt + ($tt[$q2]-1)*$maxt2 + ($tt[$q1]-1)*$maxt3 + $tt[$j] ; # i>l lkji
                      }
                      $oc1234[$dijkl]++ ; 
                      $nt1234++ ;
                    }
                  }		 
                }
              }
            }
          }
        }
      }
    } # end loop over all atoms in a SMILES

} # end of loop over SMILES

close (INPU) or die "error closing $CLIST : $!\n";

print "\n" ;
print "number of compounds $nhin\n" ;
print "number of atoms     $ntat\n" ;
print "number of bonds     $nt12\n" ;
print "number of angles    $nt123\n" ;
print "number of torsions  $nt1234\n" ;
print "\n" ;

# avoid any division or by zero or log(0) later on
if ($nt12 < 1) {$nt12 = 1} # no bonds at all
if ($nt123 < 1) {$nt123 = 1} # no angles  at all
if ($nt1234 < 1) {$nt1234 = 1} # no torsions at all

$trhold     = 1e-6 ; 
$trhold12   = 1e-12; 
$trhold123  = 1e-15 ; 
$trhold1234 = 1e-18 ; 

# determine probabilities p_i and value for null hypothesises

for ($j=1 ; $j<=$maxt; $j++) {
  if ($ocp[$j] < 1) {$ocp[$j] = 1} # avoid multiplication by zero for non-occuring types
  $soc12[$j]   = ($ocp[$j] * $val[$j]) / $nt12 ; 
  $soc123[$j]  = ($ocp[$j] * $val[$j]) / $nt123 ; 
  $soc1234[$j] = ($ocp[$j] * $val[$j]) / $nt1234 ; 
  if ($ocp[$j] < $trhold) {$ocp[$j] = $trhold } # atom type does not occur
  $ocp[$j] = $ocp[$j] / $ntat ; # p_i : probability of atom type i
}


# compute propabilities for matrix entries S_ij = ln(q_ij/(p_i * p_j)
#
# since not all combination of atom type i to atom type j are possible,
# and furthermore i and j are involved in multiple pairwise interactions
# the Null hypothesis p_i * p_j *... is computed as
#
#        product of (count of atomtype i * valence of atomtype i * number of involved atoms)
# p_ij = ------------------------------------------------------------------------------------
#              doubles counts * count of interactions ^ (number of involved atoms)
#
# doubles = 2 for bonds (ji = ij), 1.6875 for angles (kji = ijk), 1.333 for torsions (lkji = ijkl) 
#

for ($i=1; $i <= $maxt; $i++) { 
  for ($j=$i; $j <= $maxt; $j++) { # j>=i
    $dij = ($i-1) * $maxt + $j ; # index ij
    if ($oc12[$dij] > 0) {
      $tmp = $soc12[$i] * $soc12[$j] * 2.0 ;  # p_ij
      if ($tmp < $trhold12) {$tmp = $trhold12} ;
      $s12[$dij] = $tmp ;
    }
  }
}

for ($i=1; $i <= $maxt; $i++) {
  for ($j=1; $j <= $maxth; $j++) { 
    for ($k=$i; $k <= $maxt; $k++) { # k>=i
      $dijk = ($i-1) * $maxt + ($j-1) * $maxt2 + $k ; # index ijk
      if ($oc123[$dijk] > 0) {
#       $tmp = $soc123[$i] * $soc123[$j] * $soc123[$k] * 18.0 ; # p_ijk
        $tmp = $soc123[$i] * $soc123[$j] * $soc123[$k] * 16.0 ; # p_ijk
        if ($tmp < $trhold123) {$tmp = $trhold123} ;
        $s123[$dijk] = $tmp ;
      }
    }
  }
}

for ($i=1; $i <= $maxt; $i++) {
  for ($j=1; $j <= $maxth; $j++) { 
    for ($k=1; $k <= $maxth; $k++) {
      for ($l=$i; $l <= $maxt; $l++) { # l>i
        $dijkl = ($i-1) * $maxt + ($j-1) * $maxt2 + ($k-1) * $maxt3 + $l ; # index ijkl
        if ($oc1234[$dijkl] > 0) {
#         $tmp = $soc1234[$i] * $soc1234[$j] * $soc1234[$k] * $soc1234[$l] * 256.0 ;
          $tmp = $soc1234[$i] * $soc1234[$j] * $soc1234[$k] * $soc1234[$l] * 192.0 ; # p_ijkl
          if ($tmp < $trhold1234) {$tmp = $trhold1234} ;
          $s1234[$dijkl] = $tmp ;
        }
      }
    }
  }
}

# check if sum of probabilities adds up to 1.0

print "sum of probabilities (should be close to 1.0)\n" ;

$ssum = 0 ;
for ($i=1 ; $i<=$maxt; $i++) {
  $ssum = $ssum + $ocp[$i] ; 
}
print "atoms    $ssum\n" ;

$ssum = 0 ;
for ($i=1; $i <= $maxt; $i++) {
  for ($j=$i; $j <= $maxt; $j++) { # j>=i
    $dij = ($i-1) * $maxt + $j ; # index ij
    if ($oc12[$dij] > 0) {
      $ssum = $ssum + $s12[$dij] ;
      if ($s12[$dij] < $trhold12) {$s12[$dij] = $trhold12}
      $s12[$dij] = log($oc12[$dij] / ($nt12 * $s12[$dij])) ;
    }
  }
}
print "bonds    $ssum\n" ;

$ssum = 0 ;
for ($i=1; $i <= $maxt; $i++) {
  for ($j=1; $j <= $maxth; $j++) { 
    for ($k=$i; $k <= $maxt; $k++) { # k>=i
      $dijk = ($i-1) * $maxt + ($j-1) * $maxt2 + $k ; # index ijk
      if ($oc123[$dijk] > 0) {
        $ssum = $ssum + $s123[$dijk] ;
        if ($s123[$dijk] < $trhold123) {$s123[$dijk] = $trhold123}
        $s123[$dijk] = log($oc123[$dijk] / ($nt123 * $s123[$dijk])) ;
      }
    }
  }
}
print "angles   $ssum\n" ;


$ssum = 0 ;
for ($i=1; $i <= $maxt; $i++) {
  for ($j=1; $j <= $maxth; $j++) { 
    for ($k=1; $k <= $maxth; $k++) {
      for ($l=$i; $l <= $maxt; $l++) { # l> i
        $dijkl = ($i-1) * $maxt + ($j-1) * $maxt2 + ($k-1) * $maxt3 + $l ; # index ijkl
        if ($oc1234[$dijkl] > 0) {
          $ssum = $ssum + $s1234[$dijkl] ;
          if ($s1234[$dijkl] < $trhold1234) {$s1234[$dijkl] = $trhold1234}
          $s1234[$dijkl] = log($oc1234[$dijkl] / ($nt1234 * $s1234[$dijkl])) ;
        }
      }
    }
  }
}
print "torsions $ssum\n" ;

# write matrix filesm = $MNAME.$k.'.mtx' ;

for ($n=1 ; $n <= 4 ; $n++) {
  $tnam = $MNAME.$n.'.mtx' ;
  open(DATA,"> $tnam") or die "error writing to $tnam : $!\n"; 

  if ($n == 1) {
    for ($i=1 ; $i<=$maxt; $i++) {
      $tmp = $ocp[$i] * $ntat ;
#     printf DATA ("%-2s%9.6f",$t[$i],$ocp[$i]) ;
#     printf DATA ("%-2s%9.6f%7i",$t[$i],$ocp[$i],$tmp) ;
      printf DATA ("%-2s%9.6f",$t[$i],$ocp[$i]) ;
      print DATA " $tmp" ;
      print DATA "\n" ;
    }
  }

  if ($n == 2) {
    for ($i=1; $i <= $maxt; $i++) {
      for ($j=$i; $j <= $maxt; $j++) { # j>=i
        $dij = ($i-1) * $maxt + $j ; # index ij
	if ($oc12[$dij] > 0) {
#         printf DATA ("%-2s%1s%-2s%8.3f",$t[$i],"-",$t[$j],$s12[$dij]) ;
#         printf DATA ("%-2s%1s%-2s%8.3f%7i",$t[$i],"-",$t[$j],$s12[$dij],$oc12[$dij]) ;
          printf DATA ("%-2s%1s%-2s%8.3f",$t[$i],"-",$t[$j],$s12[$dij]) ;
	  print DATA " $oc12[$dij]" ;
          print DATA "\n" ;
        }
      }
    }
  }

  if ($n == 3) {
    for ($i=1; $i <= $maxt; $i++) {
      for ($j=1; $j <= $maxth; $j++) { 
        for ($k=$i; $k <= $maxt; $k++) { # k>=i
          $dijk = ($i-1) * $maxt + ($j-1) * $maxt2 + $k ; # index ijk
          if ($oc123[$dijk] > 0) {
#           printf DATA ("%-2s%1s%-2s%1s%-2s%8.3f",$t[$i],"-",$t[$j],"-",$t[$k],$s123[$dijk]) ;
#           printf DATA ("%-2s%1s%-2s%1s%-2s%8.3f%7i",$t[$i],"-",$t[$j],"-",$t[$k],$s123[$dijk],$oc123[$dijk]) ;
            printf DATA ("%-2s%1s%-2s%1s%-2s%8.3f",$t[$i],"-",$t[$j],"-",$t[$k],$s123[$dijk]) ;
	    print DATA " $oc123[$dijk]" ;
            print DATA "\n" ;
          }
        }
      }
    }
  }

  if ($n == 4) {
    for ($i=1; $i <= $maxt; $i++) {
      for ($j=1; $j <= $maxth; $j++) { 
        for ($k=1; $k <= $maxth; $k++) {
          for ($l=$i; $l <= $maxt; $l++) { # l> i
            $dijkl = ($i-1) * $maxt + ($j-1) * $maxt2 + ($k-1) * $maxt3 + $l ; # index ijkl
            if ($oc1234[$dijkl] > 0) {
#             printf DATA ("%-2s%1s%-2s%1s%-2s%1s%-2s%8.3f",$t[$i],"-",$t[$j],"-",$t[$k],"-",$t[$l],$s1234[$dijkl]) ;
#             printf DATA ("%-2s%1s%-2s%1s%-2s%1s%-2s%8.3f%7i",$t[$i],"-",$t[$j],"-",$t[$k],"-",$t[$l],$s1234[$dijkl],$oc1234[$dijkl]) ;
              printf DATA ("%-2s%1s%-2s%1s%-2s%1s%-2s%8.3f",$t[$i],"-",$t[$j],"-",$t[$k],"-",$t[$l],$s1234[$dijkl]) ;
	      print DATA " $oc1234[$dijkl]" ;
              print DATA "\n" ;
            }
          }
        }
      }
    }
  }

  close(DATA) ;
}

print "\nsuccessful completion\n" ;

exit(0) ;

sub smi2hin {

# input:
# $smilesstr    # actual SMILES string
#
# output:
# $nat          # number of atoms in this SMILES
# $el[$nat]     # element of atom $nat
# $t0[$nat]     # atom type of atom $nat
# $nn[$nat]     # number of neighbors of atom $nat
# $nb[$nat][$nn[$nat]]  # neighbor matrix of atom $nat

$dative = 1 ;
$neutra = 1 ;  # neutralize acidic oxygens
$aromat = 1 ;  # force aromatic bond information in .hin file
$hyperc = 0 ;  # use MM+ force field atom types

#$hinname = " " ;
$dcount = 0 ;     # counter for dummy filenames in case no CID is specified
$natoms = 0           ;  # total number of atoms
$nheavy = 0           ;  # number of non-hydrogen atoms
$nhydr = 0            ;  # number of hydrogen atoms

$smi = $smilesstr  ;     # compound SMILES

local $i = 0 ;
local $j = 0 ;
local $k = 0 ;
local $kk = 0 ;
local $ll = 0 ;
local $mm = 0 ;
local $nn = 0 ;
local $tt = 0 ;
local $val = 0 ;

  if ($smi ne "") { 

# substitute [NH] to N
    $smi =~ s/\[NH\]/N/g ;

# substitute some common isotopes
    $smi =~ s/\[2H\]/H/g ;
    $smi =~ s/\[13C\]/C/g ;
    $smi =~ s/\[11C\]/C/g ;
    $smi =~ s/\[10B\]/B/g ;
    $smi =~ s/\[18F\]/F/g ;
    $smi =~ s/\[131I\]/I/g ;

#   print "$smi\n" ; # debug only

#   now convert SMILES to .hin
#   interprete SMILES: get each character build up connection matrix
    $natoms = 0      ;  # total number of atoms
    $nheavy = 0      ;  # number of non-hydrogen atoms
    $nhydr = 0       ;  # number of hydrogen atoms
    $single = "s"    ;
    $double = "d"    ;
    $triple = "t"    ;
    $aromatic = "a"  ;
    $pos = 0         ;  # current position / atom  in SMILES string
    $bat = 0         ;  # last atom position (also from where branching occurs)
    $cm1 = " "       ; 

# init arrays
    for ($i = 0; $i <= length($smi) ; $i++) {
       $neighbors[$i] = "" ;
       $el[$i] = "" ;    # atom position in SMILES string
       $elem[$i] = "" ;  # atoms numbered consequtively
       $emap[$i] = -1 ;  # map conseq. atoms position to pos. in SMILES
       $chrg[$i] = 0 ;
       $nsub[$i] = 0 ;   # number of substituents of each atom
       $bondlist[$i] = "" ;
    }
# number of ring systems that are open at the same time
# is limited here to 9 !
    for ($i = 0; $i <= 9  ; $i++) { 
       $ring[$i] = -1 ;
    }

    for ($j=1 ; $j <= length($smi) ; $j++) {
      $c1 = substr($smi,$j-1,1) ;   # one character (e.g. C, N, O)
      if ($j < length($smi)) {
        $c2 = substr($smi,$j,1) ;
      }
      else { 
        $c2 = "" ;                  # next character (e.g. Cl, Br, Si)
      }


# atom or branching or bond or ring opening/closing ?
# element
# still to do: treat stereoinformation @ and @@
      if ($c1 eq "@") {           # skip @ and @@
        $pos++ ;
        $cm2 = $cm1 ; # pre-preceeding character
        $cm1 = $c1 ; # preceeding character
        next ;
      }
      if ($c1 eq "H" && $cm1 eq "@") {
        $pos++ ;
        $cm2 = $cm1 ; # pre-preceeding character
        $cm1 = $c1 ; # preceeding character
        next ;
      }

# still to do: treat cis/trans information / and \


      if ($c1 =~ /[a-z]/) {next}  # skip lower case letters  
      if ($c1 eq "[" && $pos == 0) {next}  # if SMILES starts with [
      if ($c1 =~ /[A-Z]/) {       # element (always starts with upper case letter)
        $nheavy++;
        if ($c2 =~ /[a-z]/) {
          $el[$pos] = $c1.$c2 ;
        }
        else {
          $el[$pos] = $c1 ;
        }
#       $neighbors[$pos] = "$pos" ;  # obsolte !!!
        if ($pos > 0) {  # bonded to previous atom
          $neighbors[$bat] = $neighbors[$bat]." ".$pos ; 
          $neighbors[$pos] = $neighbors[$pos]." ".$bat ; 
          $nsub[$pos]++ ;
          $nsub[$bat]++ ;
          if ($c2 =~ /\+/) { $chrg[$pos] =  1 }
          if ($c2 =~ /\-/) { $chrg[$pos] = -1 }
          if ($cm1 eq "[") {$cm1 = $cm2} # cases like C=[N+] 
          if ($cm1 eq "=") {
            $bondlist[$bat] = $bondlist[$bat]." ".$double ; 
            $bondlist[$pos] = $bondlist[$pos]." ".$double ; 
          }
          elsif ($cm1 eq "#") {
            $bondlist[$bat] = $bondlist[$bat]." ".$triple ; 
            $bondlist[$pos] = $bondlist[$pos]." ".$triple ; 
          }
          elsif ($cm1 eq ":") {
            $bondlist[$bat] = $bondlist[$bat]." ".$aromatic ; 
            $bondlist[$pos] = $bondlist[$pos]." ".$aromatic ; 
          }
          else {
            $bondlist[$bat] = $bondlist[$bat]." ".$single ; 
            $bondlist[$pos] = $bondlist[$pos]." ".$single ; 
          }
        }
        $bat = $pos ;
#       if ($c2 =~ /\+/) { $chrg[$nheavy] =  1 }
#       if ($c2 =~ /\-/) { $chrg[$nheavy] = -1 }
        if ($c2 =~ /[a-z]/) { $pos++ }
      }

# open branch
# the branching atom is put on the stack
      if ($c1 =~ /[(]/) {
        push(@blist,$bat) ;
##      print "$c1 $bat\n" ;
      }

# close branch
# the latest branching atom is retrieved from the stack
      if ($c1 =~ /[)]/) {
        $bat = pop(@blist) ;
##      print "$c1 $bat\n" ;
      }

# open/close ring
      if ($c1 =~ /[1-9]/) {
        if ($ring[$c1] == -1) {  # ring opening
          $ring[$c1] = $bat ;
          $nsub[$bat]++ ;
#         print " open ring system $c1 at position $bat\n" ;
        }
        else {                   # ring closure, connect atoms
          $neighbors[$bat] = $neighbors[$bat]." ".$ring[$c1] ; 
          $neighbors[$ring[$c1]] = $neighbors[$ring[$c1]]." ".$bat ; 
          $nsub[$bat]++ ;
#         print "close ring system $c1 between $bat and $ring[$c1]\n" ;
##        print "bat $bat  ring $ring[$c1]\n" ;
          if ($cm1 eq "[") {$cm1 = $cm2} # cases like C=[N+] 
          if ($cm1 eq "=") {
            $bondlist[$bat] = $bondlist[$bat]." ".$double ; 
            $bondlist[$ring[$c1]] = $bondlist[$ring[$c1]]." ".$double ; 
          }
          elsif ($cm1 eq "#") {
            $bondlist[$bat] = $bondlist[$bat]." ".$triple ; 
            $bondlist[$ring[$c1]] = $bondlist[$ring[$c1]]." ".$triple ; 
          }
          elsif ($cm1 eq ":") {
            $bondlist[$bat] = $bondlist[$bat]." ".$aromatic ; 
            $bondlist[$ring[$c1]] = $bondlist[$ring[$c1]]." ".$aromatic ; 
          }
          else {
            $bondlist[$bat] = $bondlist[$bat]." ".$single ; 
            $bondlist[$ring[$c1]] = $bondlist[$ring[$c1]]." ".$single ; 
          }

          $ring[$c1] = -1 ; # reset to allow re-use of this ring number
        }
      }

      $cm2 = $cm1 ; # pre-preceeding character
      $cm1 = $c1 ; # preceeding character
      $pos++ ;

    } # all atoms of SMILES considered

# now derive atoms sequentially 
# set-up matrix of neighbors $neib[][], add hydrogens
# $elem[] $typ[] $charge[] $typ[] $nsubst[] $neib[][] $bond[][]

    for ($i = 0; $i < $pos ; $i++) { # loop over positions in SMILES
      if ($el[$i] =~ /[A-Z]/) {
        $natoms++ ; 
        if ($el[$i] ne "H") {
          $nheavy++ ;
        }
        else {
          $nhydr++ ;
        }
        $emap[$i] = $natoms ;    # atom position in SMILES to conseq. number
        $elem[$natoms] = $el[$i] ;
        $typ[$natoms] = "**" ;
        $charge[$natoms] = $chrg[$i] ;
        $nsubst[$natoms] = $nsub[$i] ;
#       split bond and neighbor lists
        @coln = split(/\s+/,$neighbors[$i]) ;
        @colb = split(/\s+/,$bondlist[$i]) ;
        for ($j = 1; $j <= $nsubst[$natoms] ; $j++) {
##        print "$j $coln[$j] $colb[$j]\n" ;
          $neib[$natoms][$j] = $coln[$j] ;
          $bond[$natoms][$j] = $colb[$j] ;
        }
      }
    }

#   now correct atom positions in neighbor list 
    for ($i=1 ; $i <= $natoms ; $i++) {
      for ($j = 1; $j <= $nsubst[$i] ; $j++) {
        $neib[$i][$j] = $emap[$neib[$i][$j]] ;
      }
    }

#   Determine valencies and add hydrogens
    $newato = $natoms ;
    for ($i=1 ; $i <= $natoms ; $i++) {
      $neb = 0 ;  # number of bonds 
      $val = 0 ;  # number of valencies
      if ($nsubst[$i] > 0) {
        for ($k=1 ; $k <= $nsubst[$i] ; $k++) {
          if ($bond[$i][$k] eq "s" ) {
            $neb = $neb + 1 ;
          }
          elsif ($bond[$i][$k] eq "d") {
            $neb = $neb + 2 ;
          }
          elsif ($bond[$i][$k] eq "t") {
            $neb = $neb + 3 ;
          }
          else {   # aromatic
            $neb = $neb + 1 ;
          }
        }
      }
      if ($elem[$i] eq "B" ) {
        if ($charge[$i] == -1) {
          $val = 4 ;
          $typ[$i] = "B4" ;
        }
        else {
          $val = 3 ;
          $typ[$i] = "B3" ;
        }
      }
      if ($elem[$i] eq "C" ) {
        if ($charge[$i] == -1) {
          $val = 3 ;
        }
        else {
          $val = 4 ;
        }
      }
      if ($elem[$i] eq "Si") {
        $val = 4 ;
        $typ[$i] = "SI" ;
      }
      if ($elem[$i] eq "O" ) {
        if ($charge[$i] == -1) {
          $val = 1 ;
#         $val = 0 ;
        }
        elsif ($charge[$i] == 1) {
          $val = 3 ;
        }
        else {
          $val = 2 ;
        }
        if ($neb == 1 && $dative > 0) {  # no hydrogens added to [N+][O-] 
          $nn = $neib[$i][1] ;
          if ($elem[$nn] eq "N" && $nsubst[$nn] == 3) {
            $val = 1 ;
            $typ[$i] = "O1" ;
#           print "atom $i $elem[$i] $typ[$i] $charge[$i] $nsubst[$i]\n" ;
          }
        }
        if ($charge[$i] == -1 && $neutra > 0 && $typ[$i] eq "**") {
          $nn = $elem[$neib[$i][1]] ;
          if ($nn eq "C" || $nn eq "S" || $nn eq "P" ) {
            $charge[$i] = 0 ;   # neutralize acidic oxygens
            $val = 2 ;
          }
        }
      }
      if ($elem[$i] eq "F" ) {
        $val = 1 ;
        $typ[$i] = "F" ;
      }
      if ($elem[$i] eq "Cl") {
        $val = 1 ;
        $typ[$i] = "CL" ;
      }
      if ($elem[$i] eq "Br") {
        $val = 1 ;
        $typ[$i] = "BR" ;
      }
      if ($elem[$i] eq "I" ) {
        $val = 1 ;
        $typ[$i] = "I" ;
      }

#     Nitrogen, Sulfur and Phoshorus are treated individually
      if ($elem[$i] eq "N" ) {
        if ($nsubst[$i] == 4) {
          $val = 4 ;
          $charge[$i] = 1 ;
          $typ[$i] = "NH" ; # ammonium
        }
        if ($neb > 3) {
          $val = $neb ;
          $charge[$i] = 1 ;
        }
#       if ($neb == 2) {      # wouldn't add hydogens to -N-
#         $charge[$i] = -1 ;
#         $val = 2 ;
#       }
        if ($charge[$i] == 0) {
          $val = 3 ;
        }
        if ($dative > 0) {   # convert dative to directional bonds
#       dative nitro groups to double bonds   [N+]([O-])=O  to N(=O)=O
          $oneib   = 0 ; # number of oxygens as substituents
          $onei[1] = 0 ; 
          $onei[2] = 0 ; 
          $onei[3] = 0 ; 
          $nneib   = 0 ; # number of nitrogens as substituents
          $nnei[1] = 0 ;
          $nnei[2] = 0 ;
          $nnei[3] = 0 ;
          for ($k=1 ; $k <= $nsubst[$i] ; $k++) {
            $nn = $neib[$i][$k] ;
            if ($elem[$nn] eq "O") {
              $oneib++ ;
              $onei[$oneib] = $nn ;
            }
            if ($elem[$nn] eq "N") {
              $nneib++ ;
              $nnei[$oneib] = $nn ;
            }
          }
          if ($nsubst[$i] == 3) {
            if ($oneib == 2 || $oneib == 3) {  # NO2 
              $charge[$i] = 1 ;
              if ($hyperc == 1) {
                $typ[$i] = "N1" ;   # Hyperchem assigns N1 to nitro nitrogens
              }
              else {
                $typ[$i] = "NO" ;   # MM3 assigns NO
              }
              for ($k=1 ; $k <= $oneib ; $k++) {
                $typ[$onei[$k]] = "O1" ;
#               print "atom $onei[$k] $charge[$onei[$k]] $nsubst[$onei[$k]]\n" ;
                if ($nsubst[$onei[$k]] == 1) {
#                 if ($bond[$onei[$k]][1] eq "s") {
#                   $bond[$onei[$k]][1] = "d" ; #  force N=O
#                   $charge[$onei[$k]] = 0 ;
#                 }
                }
              }
              $val = $neb ;
            }
            if ($oneib == 1) {  # N+O-
              if ($neb == 3) {  
                $typ[$i] = "N2" ;
              }
              else {
                $typ[$i] = "N1" ;
              }
              $charge[$i] = 1 ;
              $typ[$onei[1]] = "O1" ;
              $charge[$onei[1]] = -1 ;
              $val = $neb ;
            }
          }
        }
      } # end assign nitrogen

      if ($elem[$i] eq "S") {  
        if ($nsubst[$i] < 2) {
          if ($neb == 1) {
#           $val = 1 ;  # didn't add hydrogen to SX2
            $val = 2 ;  # same as for -S-
          }
          else {
            $val = 0 ;  # =S
          }
        }
        elsif ($nsubst[$i] == 2) {
          if ($neb == 3) {
            $val = 1 ;
          }
          else {
            $val = 0 ;
          }
        }
        elsif ($nsubst[$i] == 3) {
          if ($neb == 5) {
            $val = 1 ;
          }
          else {
            $val = 0 ;
          }
        }
        elsif ($nsubst[$i] == 4) {
          $val = 0 ;
        }
        else {
          $val = 0 ;
        }
      } # end assign sulfur

      if ($elem[$i] eq "P") {
        if ($neb < 4) {   
          if ($nsubst[$i] < 3) {   #
            $val = 3 ;   # PX3
            $typ[$i] = "P" ;
          }
          else {
            $val = 5 ;   # PX5
            $typ[$i] = "P5" ;
          }
        }
        elsif ($neb == 4 && $nsubst[$i] == 4) {  # [P+]X4 
          $val = 4 ;
          $charge[$i] = 1 ; 
          $typ[$i] = "P5" ;
        }
        else {  # PX5
          $val = 5 ;
          $typ[$i] = "P5" ;
        }
      } # end assign phosphorus

      if ($neb > 0) {
        $val = $val - $neb ;
      }
      else {
        $val = 0 ;
      }

#   $val is the number of hydrogens to be added
#  print "atom $i $elem[$i] nsub $nsubst[$i] bonds $neb  addhyd $val\n" ;

#     add hydrogens
      if ($val > 0) {
        for ($j=1 ; $j <= $val ; $j++) {
          $newato++ ;               # number of new hydrogen atom
          $elem[$newato] = "H" ;
          $typ[$newato] = "**" ;
          $charge[$newato] = 0 ;
          $nsubst[$newato] = 1 ;
          $neib[$newato][1] = $i ;
          $bond[$newato][1] = "s" ;
          $nsubst[$i]++ ;           # update heavy atom
          $neib[$i][$nsubst[$i]] = $newato ;
          $bond[$i][$nsubst[$i]] = "s" ;
        }
      }

    } # end determine valencies and add hydrogens
    $natoms = $newato ; # update number of atoms

#   generate topological bond matrix
    for ($i=1 ; $i <= $natoms ; $i++) {
      for ($j=1 ; $j <= $natoms ; $j++) {
        $nbo[$i][$j] = 0 ;
      }
    }
    for ($i=1 ; $i <= $natoms ; $i++) {
      $nn = $nsubst[$i] ;
      for ($j=1 ; $j <= $nn ; $j++) {
        $kk = $neib[$i][$j] ;
        $nbo[$i][$kk] = $bond[$i][$j] ; # entries: s,d,t,a
      }
    }

#     ring perception is done according to Figuera's approach
#     see J.Chem.Inf.Comput.Sci. 36 (1996) pp.986-991
#     init arrays
    $nr3 = 0 ;  # number of 3-membered rings
    $nr4 = 0 ;  # number of 4-membered rings
    $nr5 = 0 ;  # number of 5-membered rings
    $nr6 = 0 ;  # number of 6-membered rings
    $nra = 0 ;  # number of aromatic rings
    for ($i=1 ; $i <= $natoms ; $i++) {
      $ring3[$i] = 0 ;  # atom is part of a 3-membered ring
      $ring4[$i] = 0 ;  # atom is part of a 4-membered ring
      $ring5[$i] = 0 ;  # atom is part of a 5-membered ring
      $ring6[$i] = 0 ;  # atom is part of a 6-membered ring
      # Hier noch moeglich groesse Ringe (7,8) fuer 3D-Generierung
      $aring[$i] = 0 ;  # atom is part of a Hueckel aromatic ring
      $nring3[$i][0] = 0 ; # number and atoms of 3-membered rings
      $nring4[$i][0] = 0 ; # number and atoms 
      $nring5[$i][0] = 0 ; # number and atoms 
      $nring6[$i][0] = 0 ; # number and atoms 
      $atl[$i]   = 0 ;  # atom is not terminating
      $atpath[$i][0]  = 0 ;  # path of each atom 
      $atplen[$i] = 0     ;  # length of each atom path
    }

#   1st generate list of non-terminating atoms (speed up ring search)
    for ($i=1 ; $i <= $natoms ; $i++) {
      if ($elem[$i] eq "H") {next}  
      if ($elem[$i] eq "F") {next}  
      if ($elem[$i] eq "Cl") {next}  
      if ($elem[$i] eq "Br") {next}  
      if ($elem[$i] eq "I") {next}  
      if ($nsubst[$i] <= 1) {next}
      $hneib = 0 ;
      for ($j=1 ; $j <=$nsubst[$i] ; $j++) {
        $kk = $neib[$i][$j] ;
        if ($elem[$kk] eq "H") {$hneib++} 
      }
#     -CH3, -NH2, -OH terminating groups
      if ($elem[$i] eq "C" && $hneib >= 3) {next}
      if ($elem[$i] eq "N" && $hneib >= 2) {next}
      if ($elem[$i] eq "O" && $hneib >= 1) {next}
      $atl[$i] = 1 ; # not terminating atom or group
    } 

#   put all non-terminating atoms into the queue
#
##print "\nnon-terminating atoms are " ;
    $atqul = 0 ; # length of atom queue array
    for ($i=1 ; $i <= $natoms ; $i++) {
      if ($atl[$i] == 1) {
        $atqul++ ;
        push(@ntqu,$i) ;
##        print "$i " ;
      }
    }
##print "\n" ;

    for ($rn=1 ; $rn <= $atqul ; $rn++) { # loop over all non-terminating atoms
      @atqu = () ;   # non-terminating atoms (array of type queue)
      @source = () ; # preceeding atom (array of type queue)
      $t1 = shift(@ntqu) ;
      push(@atqu,$t1) ;
      for ($t2=1 ; $t2 <= $natoms ; $t2++) {
        $atpath[$t2][0]  = 0 ;  # path of each atom 
        $atplen[$t2] = 0     ;  # length of each atom path
      }
      $frsrc = 0 ;
      $nxtr  = 0 ;
      for ($i=1 ; $i <= $atqul ; $i++) {  # breadth-first-search loop
        $front = shift(@atqu) ;   # step 1; get front node and its source
##      print "current front node is atom $front\n" ;
        if ($i == 1) { # init path of first atom
          $atpath[$front][0] = $front ;
          $atplen[$front] = 1 ;
        }
        else {$frsrc = shift(@source)} 
##      print "current source atom is $frsrc\n" ;
        for ($j=1 ; $j <= $nsubst[$front] ; $j++) { # step 2
          $m = $neib[$front][$j] ;
          if ($atl[$m] == 0) {next} # skip terminating atoms
          if ($m == $frsrc) {next}  # atom connected to front node and =! source
          if ($atpath[$m][0] == 0) {     
##          print "compute path for atom $m is " ; # path empty, compute path
            for ($k=0 ; $k < $atplen[$front] ; $k++) { 
              $atpath[$m][$k] = $atpath[$front][$k] ;
            } 
            $atpath[$m][$atplen[$front]] = $m ; # add atom m to path
            $atplen[$m] = $atplen[$front] + 1;
            for ($k=0 ; $k < $atplen[$m] ; $k++) {
##            print " $atpath[$m][$k]" ;
            }
##          print "\n" ;
            push(@atqu,$m) ;       # add atom $m to atom queue
            push(@source,$front) ; # add front node of atom $m to queue
##          print "adding atom $m to queue\n" ;
##          print "adding atom $front to source queue\n" ;
          }
          else { # compute intersection of path[front node] and path[atom m]
##          print "path to atom $m exists\n" ;
            $isectl = 0 ; # count of intersecting atoms
            for ($k1=0 ; $k1 < $atplen[$m] ; $k1++) {
              for ($k2=0 ; $k2 < $atplen[$front] ; $k2++) {
                if ($atpath[$m][$k1] == $atpath[$front][$k2]) { 
                  $isectl++;
                }
              }
            }
            if ($isectl == 1) { # one atom in common => ring closure
#             print "ring closure between atoms $front and $m\n" ;
#             compute new ring set containing atoms of path[m]+path[front node]
              @newlt = () ; # init with empty array
              for ($k1=0 ; $k1 < $atplen[$m] ; $k1++) {
                push(@newlt, $atpath[$m][$k1]) ;
              }
              for ($k2=0 ; $k2 < $atplen[$front] ; $k2++) {
                push(@newlt, $atpath[$front][$k2]) ;
              }
              @newl1 = sort {$a <=> $b} @newlt ; # sort common atom path
##            print "common path is @newl1\n" ;
#             remove double atoms
              $rsize = 0 ;
              $atold = 0 ;
##            print "ring contains " ;
              for ($k1=0 ; $k1 < $atplen[$m]+$atplen[$front] ; $k1++) {
                $tt = shift(@newl1) ;
                if ($tt != $atold) {
                  $newring[$rsize] = $tt ;
                  $rsize++ ;
                }
                $atold = $tt ;
              }
              for ($k=0 ; $k < $rsize ; $k++) {
##              print " $newring[$k]"
              }
#             print "\n" ;       
#             assign atoms to corresponding ring systems
#             and check if this ring was already found 
              if ($rsize < 7) {
                if ($rsize == 3) {
                  for ($k1=0 ; $k1 < 3 ; $k1++) {
                    $tt = $newring[$k1] ;
                    $ring3[$tt] = 1 ;
                  }
#                 loop over all existing 3-membered rings
                  $atold = 0 ;
                  for ($k1=1 ; $k1 <= $nr3 ; $k1++) { 
                    $atold = 0 ;
                    for ($l1=0 ; $l1 < 3 ; $l1++) {
                      $tt = $newring[$l1] ;
                      for ($l2=0 ; $l2 < 3 ; $l2++) {
                        if ($tt == $nring3[$k1][$l2]) {$atold++} 
                      }
                    }
                    if ($atold >= 3) {last} # ring already present
                  }
                  if ($atold < 3) { # ring not present yet
                    $nr3++ ;
##                  print "3-membered ring no $nr3 contains" ;
                    for ($l1=0 ; $l1 < 3 ; $l1++) {
                      $nring3[$nr3][$l1] = $newring[$l1] ;
##                    print " $newring[$l1]" ;
                    }
##                  print "\n" ;
                  }
                }
                if ($rsize == 4) {
                  for ($k1=0 ; $k1 < 4 ; $k1++) {
                    $tt = $newring[$k1] ;
                    $ring4[$tt] = 1 ;
                  }
              # loop over all existing 4-membered rings
                  $atold = 0 ;
                  for ($k1=1 ; $k1 <= $nr4 ; $k1++) { 
                    $atold = 0 ;
                    for ($l1=0 ; $l1 < 4 ; $l1++) {
                      $tt = $newring[$l1] ;
                      for ($l2=0 ; $l2 < 4 ; $l2++) {
                        if ($tt == $nring4[$k1][$l2]) {$atold++} 
                      }
                    }
                    if ($atold >= 4) {last} # ring already present
                  }
                  if ($atold < 4) { # ring not present yet
                    $nr4++ ;
##                  print "4-membered ring no $nr4 contains" ;
                    for ($l1=0 ; $l1 < 4 ; $l1++) {
                      $nring4[$nr4][$l1] = $newring[$l1] ;
##                    print " $newring[$l1]" ;
                    }
##                  print "\n" ;
                  }
                }
                if ($rsize == 5) {
                  for ($k1=0 ; $k1 < 5 ; $k1++) {
                    $tt = $newring[$k1] ;
                    $ring5[$tt] = 1 ;
                  }
              # loop over all existing 5-membered rings
                  $atold = 0 ;
                  for ($k1=1 ; $k1 <= $nr5 ; $k1++) { 
                    $atold = 0 ;
                    for ($l1=0 ; $l1 < 5 ; $l1++) {
                      $tt = $newring[$l1] ;
                      for ($l2=0 ; $l2 < 5 ; $l2++) {
                        if ($tt == $nring5[$k1][$l2]) {$atold++} 
                      }
                    }
                    if ($atold >= 5) {last} # ring already present
                  }
                  if ($atold < 5) { # ring not present yet
                    $nr5++ ;
##                  print "5-membered ring no $nr5 contains" ;   
                    for ($l1=0 ; $l1 < 5 ; $l1++) {
                      $nring5[$nr5][$l1] = $newring[$l1] ;
##                    print " $newring[$l1]" ;                  
                    }
##                  print "\n" ;                                
                  }
                }
                if ($rsize == 6) {
                  for ($k1=0 ; $k1 < 6 ; $k1++) {
                    $tt = $newring[$k1] ;
                    $ring6[$tt] = 1 ;
                  }
                  # loop over all existing 6-membered rings
                  $atold = 0 ;
                  for ($k1=1 ; $k1 <= $nr6 ; $k1++) { 
                    $atold = 0 ;
                    for ($l1=0 ; $l1 < 6 ; $l1++) {
                      $tt = $newring[$l1] ;
                      for ($l2=0 ; $l2 < 6 ; $l2++) {
                        if ($tt == $nring6[$k1][$l2]) {$atold++} 
                      }
                    }
                    if ($atold >= 6) {last} # ring already present
                  }
                  if ($atold < 6) { # ring not present yet
                    $nr6++ ;
##                    print "6-membered ring no $nr6 contains" ;
                    for ($l1=0 ; $l1 < 6 ; $l1++) {
                      $nring6[$nr6][$l1] = $newring[$l1] ;
##                    print " $newring[$l1]" ;
                    }
##                  print "\n" ;
                  }
                }
              }
              $nxtr = 1 ;
              last ; # start with next atom as root
            }
            if ($nxtr == 1) {last} 
          }
          if ($nxtr == 1) {last} 
        }
        if ($nxtr == 1) {last} # start from next non-terminating atom
      }
#     print "###\n" ;
    } # end of loop over all non-terminating atoms

# assign aromatic rings  
# $aring[$i] = 1 ;  # atom is part of a Hueckel aromatic ring
#
# Hueckel aromatic rings: only 5- and 6-membered rings 
# check for  
# 6-membered ring: 3 double bonds of C and N, but not exocyclic
# 5-membered ring: 2 double bonds of C and N and
#                    O with two neighbors or
#                    S with two neighbors
#
# This approach does not work for case such as
#         
#   //\ //\   Here, only the right ring is recognizes as
#   |  |  ||  being aromatic, since the left one possess
#   \\/ \\/   two exocyclic double bonds.
#     

    for ($i=1 ; $i <= $nr6 ; $i++) { # check all 6-membered rings
      $dbc = 0 ; # double bonds of carbons
      $dbn = 0 ; # double bonds of nitrogens
      for ($j=0 ; $j < 6 ; $j++) { 
        $tt = $nring6[$i][$j] ;
        if ($elem[$tt] eq "O") {last} # these elements do not occur 
        if ($elem[$tt] eq "S") {last} # in 6-membered aromatic rings
        if ($elem[$tt] eq "P") {last}
        if ($elem[$tt] eq "Si") {last}
        if ($elem[$tt] eq "C") {
          if ($nsubst[$tt] != 3) {
            last ;
          }
          else { 
            for ($k1=1 ; $k1 <= 3 ; $k1++) {
              $nn = $neib[$tt][$k1] ; # double bond to neighbor in the same ring
              # double bonds are counted twice this way !
              if ($bond[$tt][$k1] eq "d" || $bond[$tt][$k1] eq "a") { 
                for ($k2=0 ; $k2 < 6 ; $k2++) {
                  if ($nn == $nring6[$i][$k2]) {$dbc++}
                }
              }
            }
          }
        }
        if ($elem[$tt] eq "N") {
          if ($nsubst[$tt] != 2) {
            last ;
          }
          else { 
            for ($k1=1 ; $k1 <= 2 ; $k1++) {
              $nn = $neib[$tt][$k1] ; # double bond to neighbor in the same ring
#             double bonds are counted twice this way !
              if ($bond[$tt][$k1] eq "d" || $bond[$tt][$k1] eq "a") { 
                for ($k2=0 ; $k2 < 6 ; $k2++) {
                  if ($nn == $nring6[$i][$k2]) {$dbn++}
                }
              }
            }
          }
        }
      }
#     print "6-membered ring no $i contains $dbc C= and $dbn N= bonds\n" ;
      if ($dbc+$dbn == 6) { # aromatic ring  (double bonds counted twice)
        $nra++ ;
        for ($l1=0 ; $l1 < 6 ; $l1++) {
          $tt = $nring6[$i][$l1] ;
          $aring[$tt] = 1 ;  
        }
        if ($aromat == 1) {
          for ($l1=0 ; $l1 < 6 ; $l1++) { # update bonding information
            $tt = $nring6[$i][$l1] ;
            for ($k1=1 ; $k1 <= $nsubst[$tt] ; $k1++) {
              $nn = $neib[$tt][$k1] ;
              for ($k2=0 ; $k2 < 6 ; $k2++) {
                if ($nn == $nring6[$i][$k2]) {
                  $nbo[$tt][$nring6[$i][$k2]] = "a" ;
                  $bond[$tt][$k1] = "a" ;
                }
              }
            }
          }
        }
      }
    }

    for ($i=1 ; $i <= $nr5 ; $i++) { # check all 5-membered rings
      $dbc = 0 ; # double bonds of carbons
      $dbn = 0 ; # double bonds of nitrogens
      $dbo = 0 ; # count of oxygens and sulfurs with two substituents
      for ($j=0 ; $j < 5 ; $j++) { 
        $tt = $nring5[$i][$j] ;
        if ($elem[$tt] eq "P")  {last} # these elements do not occur 
        if ($elem[$tt] eq "Si") {last} # in 6-membered aromatic rings
        if ($elem[$tt] eq "C") {
          if ($nsubst[$tt] != 3) {
            last ;
          }
          else { 
            for ($k1=1 ; $k1 <= 3 ; $k1++) {
              $nn = $neib[$tt][$k1] ; # double bond to neighbor in the same ring
#             double bonds are counted twice this way !
              if ($bond[$tt][$k1] eq "d" || $bond[$tt][$k1] eq "a") { 
                for ($k2=0 ; $k2 < 5 ; $k2++) {
                  if ($nn == $nring5[$i][$k2]) {$dbc++}
                }
              }
            }
          }
        }
        if ($elem[$tt] eq "N") {
          if ($nsubst[$tt] != 2) {
            last ;
          }
          else { 
            for ($k1=1 ; $k1 <= 2 ; $k1++) {
              $nn = $neib[$tt][$k1] ; # double bond to neighbor in the same ring
#             double bonds are counted twice this way !
              if ($bond[$tt][$k1] eq "d" || $bond[$tt][$k1] eq "a") { 
                for ($k2=0 ; $k2 < 5 ; $k2++) {
                  if ($nn == $nring5[$i][$k2]) {$dbn++}
                }
              }
            }
          }
        }
        if ($elem[$tt] eq "O" || $elem[$tt] eq "S") {
          if ($nsubst[$tt] == 2) {$dbo++}  
        }
      }
#     print "5-membered ring no $i contains $dbc C= and $dbn N= bonds\n" ;
#     print "                     and $dbo oxygens and sulfurs\n" ;
      if ($dbc+$dbn == 4 && $dbo == 1) { # aromatic ring  
        $nra++ ;
        for ($l1=0 ; $l1 < 5 ; $l1++) {
          $tt = $nring5[$i][$l1] ;
          $aring[$tt] = 1 ;  
        }
        if ($aromat == 1) {
          for ($l1=0 ; $l1 < 5 ; $l1++) { # update bonding information
            $tt = $nring5[$i][$l1] ;
            for ($k1=1 ; $k1 <= $nsubst[$tt] ; $k1++) {
              $nn = $neib[$tt][$k1] ;
              for ($k2=0 ; $k2 < 5 ; $k2++) {
                if ($nn == $nring5[$i][$k2]) {
                  $nbo[$tt][$nring5[$i][$k2]] = "a" ;
                  $bond[$tt][$k1] = "a" ;
                }
              }
            }
          }
        }
      }
    }

# check ring assignment   
#print "\natom  3ring  4ring  5ring  6ring  aromat\n" ;
#for ($k=1 ; $k <= $natoms ; $k++) {
#  print "$k\t$ring3[$k]\t$ring4[$k]\t$ring5[$k]\t$ring6[$k]\t$aring[$k]\n" ;
#}
#print "\n" ;


# Assign MM+ force field atom types (similar to MM2 and MM3)
#

    for ($i=1 ; $i <= $natoms ; $i++) { # assign non-hydrogen atoms first
      if ($typ[$i] ne "**") {next}      # type already assigned
      $nn = $nsubst[$i] ;               # number of neighbors
  # The sequence is ordered in decreasing frequency of elements 
  # found in molecules to speed up things somewhat

      if ($elem[$i] eq "C" && $nn > 0) {                        # carbon
        if ($nn == 4) {                                         # sp3
          $typ[$i] = "C4" ;
          if ($ring4[$i] == 1) {$typ[$i] = "CB"} # cyclobutane
          if ($ring3[$i] == 1) {$typ[$i] = "CP"} # cyclopropane
      # atom type for 3-membered ring superseeds larger rings
          next ;
        }
        if ($nn == 3) {                                         # sp2
          $typ[$i] = "C3" ;
          if ($ring4[$i] == 1) {$typ[$i] = "CC"} # cyclobutene
          if ($ring3[$i] == 1) {$typ[$i] = "CZ"} # cyclopropene
          $oneib = 0 ;         # >C=O ?
          $nneib = 0 ;
          for ($j=1 ; $j <= $nn ; $j++) {
            $kk = $neib[$i][$j] ;
            if ($elem[$kk] eq "O" && $bond[$i][$j] eq "d") {
              $oneib++ ;
            }
            if ($elem[$kk] eq "N") {$nneib++}
          }
          if ($oneib > 0) {
            $typ[$i] = "CO" ;
            if ($ring4[$i] == 1) {               # cyclobutanone
              if ($nneib < 1) {$typ[$i] = "CD"}  # except lactim
            }
            if ($ring3[$i] == 1) {               # cyclopropanone
              if ($nneib < 1) {$typ[$i] = "CE"}  # except lactim
            }
            next ;
          }
          if ($aring[$i] == 1) {  # aromatic 
            $typ[$i] = "CA" ;
            next ;
          }
        }
        if ($nn == 2) {                                         # sp
          $typ[$i] = "C2" ;
          next ;
        }
        if ($nn == 1) {   # sp isonitrile [N+]#[C-]
          $typ[$i] = "C2" ;
          next ;
        }
        if ($charge[$i] == 1) {  # carbonium
          $typ[$i] = "C+" ;
          next ;
        }
        if ($typ[$i] eq "**") {  # default
#         $typ[$i] = "C?" ;
          $typ[$i] = "C4" ;
          next ;
        } 
      }

      if ($elem[$i] eq "O" && $nn > 0) {                        # oxygen
        if ($nn == 2) { 
          $typ[$i] = "O2" ;
          if ($ring3[$i] == 1) {
            $typ[$i] = "OE" ;      # expoxide
            next ;
          }
          if ($ring5[$i] == 1) {
            $oneib = 0;
            for ($j=1 ; $j <= $nn ; $j++) {
              $kk = $neib[$i][$j] ;
              if ($elem[$kk] eq "C" && $nsubst[$kk] == 3) {
                $oneib++ ;
              }
            }
#           check if aromatic ring is furane (OF) or contains N or S (O2)
            if ($oneib == 2 && $aring[$i] == 1) {  # Car-O-Car
              for ($j=1 ; $j <= $nr5 ; $j++) {
                $m5 = 0 ;
                for ($k=0 ; $k < 5 ; $k++) {
                  $kk = $nring5[$j][$k] ;
                  if ($kk == $i) {$m5++}
                  if ($kk == $neib[$i][1]) {$m5++}
                  if ($kk == $neib[$i][2]) {$m5++}
                }
                if ($m5 == 3) {  # O and its neighbors are in ring $j
                  $m5 = $j ;
                  last ;
                }
              }
              $nns = 0 ;
              for ($j=0 ; $j < 5 ; $j++) {
                $kk = $nring5[$m5][$j] ;
                if ($elem[$kk] eq "N" || $elem[$kk] eq "S") {$nns++}
              }
              if ($nns == 0) {
                $typ[$i] = "OF" ;  # furane
              }
              else {
                $typ[$i] = "O2" ;  # other heteroaromatic 5-ring
              }
              next ;
            }
          }
        }
        if ($nn == 1) { 
          $kk = $neib[$i][1] ;
          if ($elem[$kk] eq "C" || $elem[$kk] eq "S" || $elem[$kk] eq "P") {
            if ($bond[$i][1] eq "d") {              # acidic oxygens
              $typ[$i] = "O1" ; # carbonyl oxygen
            }
            else {
              $typ[$i] = "OC" ; # carboxylate oxygen
            }
            next ;
          }
          if ($elem[$kk] eq "N") {
            if ($bond[$i][1] eq "s") {
              $typ[$i] = "ON" ;   # amine oxide oxygen
            }
            else {
              $typ[$i] = "O1" ;   # N=O, N(=O)(=O) 
            }
            next ;
          }
        }
        if ($typ[$i] eq "**") {  # default
#         $typ[$i] = "O?" ;
          $typ[$i] = "O2" ;
          next ;
        } 
      }

      if ($elem[$i] eq "S" && $nn > 0) {                        # sulfur
        if ($nn == 1) {
          $typ[$i] = "S2" ;
          next ;
        }
        if ($nn == 2) {
          $typ[$i] = "S2" ;
          $oneib = 0;
          for ($j=1 ; $j <= $nn ; $j++) {
            $kk = $neib[$i][$j] ;
            if ($elem[$kk] eq "C" && $nsubst[$kk] == 3) {
              $oneib++ ;
            }
          }
          if ($oneib == 2 && $aring[$i] == 1) {  # Car-S-Car
            $typ[$i] = "SA" ;  # thiophen
            next ;
          }
        }
        if ($nn == 3) {
          $oneib = 0;
          for ($j=1 ; $j <= $nn ; $j++) {
            $kk = $neib[$i][$j] ;
            if ($elem[$kk] eq "O" && $nsubst[$kk] == 1) {
              $oneib++ ;
            }
          }
          if ($oneib > 0) {  
            $typ[$i] = "SO" ;  # >S=O
            next ;
          }
        }
        if ($nn == 4) {
          $typ[$i] = "S4" ;  # >S(=O)(=O)
          next ;
        }
        if ($typ[$i] eq "**") {  # default
#         $typ[$i] = "S?" ;
          $typ[$i] = "S4" ;
          next ;
        } 
      }

      if ($elem[$i] eq "N" && $nn > 0) {                        # nitrogen
        if ($nn == 4) {
#         $typ[$i] = "N4" ;  # ammonium
          $typ[$i] = "NH" ;  # ammonium
          next ;
        }
        if ($nn == 1) {
          $typ[$i] = "N1" ;  # sp1
          if ($hyperc == 1) {
            if ($bond[$i][1] eq "d" && $elem[$neib[$i][1]] eq "N") {
              $typ[$i] = "NA" ; # -N=N=NA assignment of Hyperchem
            }
          }
          next ;
        }
        if ($nn == 2 || $nn ==3) {
          if ($nn == 3) {$typ[$i] = "N3"}  # default 
          if ($nn == 2) {$typ[$i] = "N2"}  # default
          $hneib = 0 ;
          $oneib = 0 ;
          $nneib = 0 ;
          $cneib = 0 ;
          $sneib = 0 ;
          for ($j=1 ; $j <= 3 ; $j++) { 
            $hnei[$j] = 0 ; 
            $onei[$j] = 0 ; 
            $nnei[$j] = 0 ; 
            $cnei[$j] = 0 ; 
            $snei[$j] = 0 ;
          }
          for ($j=1 ; $j <= $nn ; $j++) { # determine kind of substituents
            $kk = $neib[$i][$j] ;
            if ($elem[$kk] eq "H") {
              $hneib++ ;
              $hnei[$hneib] = $kk ;
            }
            if ($elem[$kk] eq "O") {
              $oneib++ ;
              $onei[$oneib] = $kk ;
            }
            if ($elem[$kk] eq "N") {
              $nneib++ ;
              $nnei[$nneib] = $kk ;
            }
            if ($elem[$kk] eq "C") {
              $cneib++ ;
              $cnei[$cneib] = $kk ;
            }
            if ($elem[$kk] eq "S") {
              $sneib++ ;
              $snei[$sneib] = $kk ;
            }
          }
          if ($nn == 3) { 
            if ($hneib > 0) {
              if ($cneib == 1) {
                if ($nsubst[$cnei[1]] > 3) {
                  $typ[$i] = "N3" ; # nonplanar amine or amide
                  next ;
                }
                else {
                  $typ[$i] = "N2" ; # planar amine or amide
                  next ;
                }
              }
              if ($cneib > 1) {
                if ($cneib == 2 && $hneib == 1) {
                  if ($nsubst[$cnei[1]] == 3 || $nsubst[$cnei[2]] == 3) {
                    $typ[$i] = "N2" ; # planar amine 
#                   check for pyrrole ring
                    if ($ring5[$i] == 1) {
                      for ($j=1 ; $j <= $nr5 ; $j++) {
                        $m5 = 0 ;
                        for ($k=0 ; $k < 5 ; $k++) {
                          $kk = $nring5[$j][$k] ;
                          if ($kk == $i) {$m5++}
                          if ($kk == $cnei[1]) {$m5++}
                          if ($kk == $cnei[2]) {$m5++}
                        }
                        if ($m5 == 3) {  # N and its C neighbors are in ring $j
                          $m5 = $j ;
                        last ;
                        }
                      }
                      $nos = 0 ;
                      for ($j=0 ; $j < 5 ; $j++) {
                        $kk = $nring5[$m5][$j] ;
                        if ($elem[$kk] eq "O" || $elem[$kk] eq "S") {$nos++}
                      }
                      if ($nos == 0) {
                        $typ[$i] = "NP" ;   # pyrrole
                        next ;
                      }
                    }
                  }
                  next ;
                }
                for ($k=1 ; $k <= $cneib ; $k++) { # determine kind of substituents
                  $tt = $cnei[$k] ;
                  if ($nsubst[$tt] == 3) {
                    for ($k1=1 ; $k1 <= 3 ; $k1++) {
                      $oo = $neib[$tt][$k1] ;
                      if ($elem[$oo] eq "O" && $bond[$tt][$k1] eq "d") {
                        $typ[$i] = "N2" ; # peptide
                        next ;
                      }
                    }
                  }
                }
              }
              if ($sneib > 0) {
                if ($nsubst[$snei[1]] > 2) {
                  $typ[$i] = "N2" ;
                  next ;
                }
                if ($sneib == 2) {
                  if ($nsubst[$snei[1]] == 2 && $nsubst[$snei[2]] == 2) {
                    $typ[$i] = "N3" ;
                    next ;
                  }
                  else {
                    $typ[$i] = "N2" ;
                    next ;
                  }
                }
              }
              if ($nneib > 0) {
                $typ[$i] = "N2" ; 
                next ;
              }
            }
            else {
              if ($cneib > 0) {
                $typ[$i] = "N2" ; 
                next ;
              }
            }
          }
          if ($nn == 2) { 
            if ($oneib == 2) {     # NO2
              $typ[$i] = "NO" ;    # nitro 
              next ;
            }   
            if ($bond[$i][1] eq "t" && $bond[$i][2] eq "s") {
              $typ[$i] = "N1" ;    #   #[N-]  e.g. isonitrile
              next ;
            }
            if ($bond[$i][1] eq "s" && $bond[$i][2] eq "t") {
              $typ[$i] = "N1" ;    #   [N-]#[C+]  isonitrile
              next ;
            }
            if ($nneib == 2) {     
              if ($bond[$i][1] eq "d" && $bond[$i][2] eq "d") {
                # middle atom in -N=N=N 
                if ($hyperc == 1) {
                  $typ[$i] = "N1" ;  # Hyperchem assigns N1
                }
                else {
                  $typ[$i] = "NZ" ;  # MM3 assigns NZ
                }
                next ; 
              }
              else {
                $typ[$i] = "NA" ;    # middle atom in -N=N-N= 
                next ;
              }
            }
            if ($cneib == 2) {     
              if ($bond[$i][1] eq "d" && $bond[$i][2] eq "s") {
                if ($nsubst[$cnei[2]] == 4) {
                  $typ[$i] = "NC" ;    # imine C=N-C
                  next ;
                }
                elsif ($nsubst[$cnei[2]] == 3) {
                  $typ[$i] = "N2" ;    # C=N-Car 
                  next ;
                }
                else {
                  $typ[$i] = "NA" ;    
                  next ;
                }
              }
              if ($bond[$i][1] eq "s" && $bond[$i][2] eq "d") {
                if ($nsubst[$cnei[1]] == 4) {
                  $typ[$i] = "NC" ;    # imine C-N=C
                  next ;
                }
                elsif ($nsubst[$cnei[1]] == 3) {
                  $typ[$i] = "N2" ;    # Car-N=C    
                  next ;
                }
                else {
                  $typ[$i] = "NA" ;    
                  next ;
                }
              }

#             check for pyrrole if explicit double bonds are present
              if ($ring5[$i] == 1) {
#               print "nsub N $nsubst[$i] C1 $nsubst[$cnei[1]] C2 $nsubst[$cnei[2]] \n" ;
                if ($nsubst[$cnei[1]] == 3 && $nsubst[$cnei[2]] == 3 && $nsubst[$i] == 3) {
                  for ($j=1 ; $j <= $nr5 ; $j++) {
                    $m5 = 0 ;
                    for ($k=0 ; $k < 5 ; $k++) {
                      $kk = $nring5[$j][$k] ;
                      if ($kk == $i) {$m5++}
                      if ($kk == $cnei[1]) {$m5++}
                      if ($kk == $cnei[2]) {$m5++}
                    }
                    if ($m5 == 3) {  # N and its C neighbors are in ring $j
                      $m5 = $j ;
                    last ;
                    }
                  }
                  $nos = 0 ;
                  for ($j=0 ; $j < 5 ; $j++) {
                    $kk = $nring5[$m5][$j] ;
                    if ($elem[$kk] eq "O" || $elem[$kk] eq "S") {$nos++}
                  }
                  if ($nos == 0) {
                    $typ[$i] = "NP" ;   # pyrrole
                    next ;
                  }
                }
              }

              if ($aring[$cnei[1]] == 1 && $aring[$cnei[2]] == 1) {
                if ($ring5[$i] == 1) {
#                 check if pyrolle (NP) or other heteroaromatic ring (NA)
                  for ($j=1 ; $j <= $nr5 ; $j++) {
                    $m5 = 0 ;
                    for ($k=0 ; $k < 5 ; $k++) {
                      $kk = $nring5[$j][$k] ;
                      if ($kk == $i) {$m5++}
                      if ($kk == $cnei[1]) {$m5++}
                      if ($kk == $cnei[2]) {$m5++}
                    }
                    if ($m5 == 3) {  # N and its C neighbors are in ring $j
                      $m5 = $j ;
                      last ;
                    }
                  }
                  $nos = 0 ;
                  for ($j=0 ; $j < 5 ; $j++) {
                    $kk = $nring5[$m5][$j] ;
                    if ($elem[$kk] eq "O" || $elem[$kk] eq "S") {$nos++}
                  }
                  if ($nos == 0) {
                    $typ[$i] = "NP" ;   # pyrrole
                  }
                  else {
                    $typ[$i] = "NA" ;   # other aromatic nitrogen
                  }
                  next ;
                }
              }
            }
            if ($nneib == 1 && $oneib == 1) {
              if ($nbo[$i][$nnei[1]] eq "d" && $nbo[$i][$onei[1]] eq "s") {
                $typ[$i] = "NB" ;  # middle atom in azoxy -N=N-O-
                next ;
              }
            }
            if ($cneib == 1 && $oneib == 1) {
              if ($nbo[$i][$cnei[1]] eq "d" && $nbo[$i][$onei[1]] eq "s") {
                $typ[$i] = "NC" ;  # oxime -C=N-OH 
                next ;
              }
              if ($nbo[$i][$cnei[1]] eq "a" && $nbo[$i][$onei[1]] eq "a") {
                $typ[$i] = "NC" ;  # aromatic oxazole -C=N-O-
                next ;
              }
            }
            if ($cneib == 1 && $nneib == 1) {
              if ($nbo[$i][$cnei[1]] eq "d" && $nbo[$i][$nnei[1]] eq "s") {
                $typ[$i] = "NA" ;
#               $typ[$i] = "N2" ;
                next ;
              }
              if ($nbo[$i][$cnei[1]] eq "s" && $nbo[$i][$nnei[1]] eq "d") {
                $typ[$i] = "NA" ;
#               $typ[$i] = "N2" ;
                next ;
              }
              if ($nbo[$i][$cnei[1]] eq "a" && $nbo[$i][$nnei[1]] eq "a") {
                $typ[$i] = "NA" ;
                next ;
              }
            }
          }
        }
        if ($typ[$i] eq "**") {  # default
#         $typ[$i] = "N?" ;
          $typ[$i] = "N3" ;
          next ;
        } 
      }

    } # end of assigning non-hydrogen atoms

# Now assign hydrogen atoms types
    for ($i=1 ; $i <= $natoms ; $i++) {
      if ($typ[$i] ne "**") {next}      # type already assigned
      $nn = $nsubst[$i] ;               # number of neighbors
      if ($elem[$i] eq "H" && $nn > 0) {   # hydrogen
        $kk = $neib[$i][1] ;    # neighbor        
        $neibel = $elem[$kk] ;  # element of neighbor
        if ($neibel ne "N" && $neibel ne "O") {
          $typ[$i] = "H" ;    # H attached to C,Si,B,P,S,halogens
          next ;
        }
        if ($neibel eq "N") {           # connected to nitrogen     
          $typ[$i] = "HN" ;             # default
          if ($nsubst[$kk] > 3) {
            $typ[$i] = "HB" ;           # ammonium
            next ;
          }
          if ($typ[$kk] eq "N3" || $typ[$kk] eq "NC") {
            $typ[$i] = "HN" ;           # nonplanar amine 
            next ;
          }
          if ($typ[$kk] eq "N2" || $typ[$kk] eq "NP") {
            $typ[$i] = "HV" ;           # planar amine 
            next ;
          }
          next ;
        }
        if ($neibel eq "O") { # connected to oxygen
#                               atom types HO,HX,HV
          $typ[$i] = "HO" ;     # default
          $l1 = $neib[$kk][1] ; # next neighbor to O
          $l2 = $neib[$kk][2] ;
          if ($l1 == $i) {
            $ll = $l2 ;
          }
          else {
            $ll = $l1 ;
          }
          if ($elem[$ll] ne "C") {next}
          if ($nsubst[$ll] == 4) {
            $typ[$i] = "HO" ;  # alcohol oxygen C-C-O-H
            next ;
          }
          if ($nsubst[$ll] != 3) {next}
          for ($j=1 ; $j <= $nsubst[$ll] ; $j++) {
            $mm = $neib[$ll][$j] ;
            if ($elem[$mm] eq "C" && $nbo[$ll][$mm] eq "d") {
              $typ[$i] = "HV" ; # enol oxygen  C=C-O-H 
              next ;
            }
            if ($elem[$mm] eq "O" && $nbo[$ll][$mm] eq "d") {
              $typ[$i] = "HX" ; # carboxylic oxygen  C(=O)OH
              next ;
            }
          }
          next ;
        }
      }
    }

#   azido groups N=[N+]=[N-]  to N=N=N
#   isonitrile groups [N+]#[C-] to N#C
#   nitroxides [N+]([O-]) to =N(=O)
# 

#   copy information for output 
#
    $nat = $natoms ;
    for ($j=1 ; $j <= $natoms ; $j++) {
      $nn[$j] = $nsubst[$j] ;
      $el[$j] = $elem[$j] ;
      $t0[$j] = $typ[$j] ;
      if ($nsubst[$j] > 0) {
        for ($k=1 ; $k <= $nsubst[$j] ; $k++) {
          $nb[$j][$k] = $neib[$j][$k] ;
        }
      }
    }   

  } # end of $smi != ""
} # end of subroutine smi2hin
