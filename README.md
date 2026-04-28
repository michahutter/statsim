# computing the statistical similarity 
Chemical Similarity derived from Statistical Evaluation of Pharmaceutical Drugs
(M.C. Hutter, to be published)

perl v5.34.0 

statsim.pl
Compute the similarities between a query molecule and a list of other molecules (SMILES format)

usage: statsim.pl [-options] query_smiles.smi list_of_smiles.smi [alternative_freq_mtx]

options: -v  verbose output; 
         -d  debugging output. Also enables verbose output;
         -m  print atom to atom assignment matrix between query compound
            and the respective other compound; 
If alternative_freq_mtx is provided, those will be used instead of atpairfrq{1-4}.mtx
Output is written to standard out in space separated format:
SMILES compound-name harmonic-mean geometric-mean arithmetic-mean divided-by-smaller-molecule logarithmic-scaling

limitations:
SMILES containing lower case letters (e.g. c1ccccc1) are not allowed. 
These should be converted to Kekule structures e.g. using 
obabel <aromatic_smiles>.smi -O localized_dbs_smiles.smi -xk 
Isotopes (e.g. [13C]), except [2H] should be converted to their regular element name.
Inorganic elements and counter ions (e.g. Fe, Mg, Na, K) should be removed.


Generating alternative frequency matrices for your set of compounds:

distrib_db.pl
Compute the distributions/frequencies of atom pair interactions

usage: distrib_db.pl [-options] list_of_SMILES.smi

options: -<matrix_name>  override "atpairfrq" as matrix name; 
          <matrix_name>{1-4}.mtx  matrix files will be generated
