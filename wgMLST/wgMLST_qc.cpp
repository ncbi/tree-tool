// wgMLST_qc.cpp

/*===========================================================================
*
*                            PUBLIC DOMAIN NOTICE                          
*               National Center for Biotechnology Information
*                                                                          
*  This software/database is a "United States Government Work" under the   
*  terms of the United States Copyright Act.  It was written as part of    
*  the author's official duties as a United States Government employee and 
*  thus cannot be copyrighted.  This software/database is freely available 
*  to the public for use. The National Library of Medicine and the U.S.    
*  Government have not placed any restriction on its use or reproduction.  
*                                                                          
*  Although all reasonable efforts have been taken to ensure the accuracy  
*  and reliability of the software and data, the NLM and the U.S.          
*  Government do not and cannot warrant the performance or results that    
*  may be obtained by using this software or data. The NLM and the U.S.    
*  Government disclaim all warranties, express or implied, including       
*  warranties of performance, merchantability or fitness for any particular
*  purpose.                                                                
*                                                                          
*  Please cite the author in any work or product based on this material.   
*
* ===========================================================================
*
* Author: Vyacheslav Brover
*
* File Description:
*   wgMLST QC of data in Mongo database
*
*/


#undef NDEBUG

#include "../common.hpp"
#include "../numeric.hpp"
#include "../tsv/tsv.hpp"
using namespace Common_sp;

#include "../common.inc"



namespace 
{
  
  
struct Genome
{
  string id;
  string pdt;
  Vector<size_t> alleles;
    // Ordered, unqiue
  // Output
  struct Comp
  {
    size_t genomeIndex;
    size_t commonAlleles;
    size_t diffAlleles;
  };
  Vector<Comp> closeGenomes;
  
  
  Genome (const string &id_arg,
          const string &pdt_arg)
    : id (id_arg)
    , pdt (pdt_arg)
    { 
      alleles. reserve (10000);  // PAR
    }
};

  

Vector<Genome> genomes;  
  // genomes[i].closeGenomes[].index > i
Vector<Vector<size_t>> allele2genomes;  



void processGenome (size_t genomeIndex,
                    size_t cutoff)
{
  Genome& g = genomes [genomeIndex];
  HashMap<size_t/*genome*/,size_t> h (genomes. size ());
  for (const size_t allele : g. alleles)
    for (const size_t i : allele2genomes [allele])
      if (i > genomeIndex)
        h [i] ++;
  for (const auto& it : h)
  {
    const size_t otherIndex    = it. first;
    const size_t commonAlleles = it. second;
    ASSERT (commonAlleles <= g. alleles. size ());
    const Genome& other = genomes [otherIndex];
    ASSERT (commonAlleles <= other. alleles. size ());
    if (commonAlleles >= cutoff)
      g. closeGenomes << Genome::Comp { otherIndex
                                      , commonAlleles
                                      , g. alleles. size () + other. alleles. size () - 2 * commonAlleles
                                      };
  }
}


  
void processGenomes (size_t from,
                     size_t to,
                     Notype /*&res*/,
                     const Vector<size_t> &genomeIndexes,
                     size_t cutoff)
{
  Progress prog ((uint) (to - from), 1);  // PAR
  FOR_START (size_t, i, from, to)
  {
    prog ();
    processGenome (genomeIndexes [i], cutoff);
  }
}




struct ThisApplication final : Application
{
  ThisApplication ()
    : Application ("Print genome pairs expected to have wgMLST distances", true, false, true)
    {
      addPositional ("genus", "Taxgroup name (MongoDb \"genus\"");
      addPositional ("genomes", "genomes.tsv file (columns: genome MongoDb id, genus, PDT accession");
      addPositional ("alleles", ".tsv-file with alleles (columns: genome MongoDb id, allele MongoDb id");
      addPositional ("cutoff", "Number of common alleles to report a pair of genomes");
      addPositional ("out", "Output .tsv-file with genome pairs and the number of common alleles (match)");
    }



	void body () const final
	{
	  const string genus        = getArg ("genus");
	  const string genomesFName = getArg ("genomes");
	  const string allelesFName = getArg ("alleles");
	  const size_t cutoff       = (size_t) arg2uint ("cutoff"); 
	  const string outFName     = getArg ("out");
	  
	  QC_ASSERT (cutoff);
	  
	  
    genomes. reserve (1000000);  // PAR
	  {
  	  const TextTable genomesTab (genomesFName);
  	  genomesTab. qc ();
  	  const TextTable::ColNum genusCol  = genomesTab. col2num ("genus");
  	  const TextTable::ColNum nameCol   = genomesTab. col2num ("name");  // "PDT<N>"
  	  const TextTable::ColNum genomeCol = genomesTab. col2num ("genome");
  	  for (const StringVector& row : genomesTab. rows)
  	    if (row [genusCol] == genus)
    	    genomes << std::move (Genome (row [genomeCol], row [nameCol]));
  	}
	  cout << "# Genomes: " << genomes. size () << '\n';
	  
	  Names genomeIds (genomes. size ());
	  for (Genome& g : genomes)
	    EXEC_ASSERT (genomeIds. insert (g. id));
	  ASSERT (genomeIds. size () == genomes. size ());
	  
	  Names alleleIds (10000000);  // PAR
	  allele2genomes. reserve (alleleIds. capacity ());
    size_t odd = 0;
    {
      LineInput f (allelesFName, 10000000);  // PAR
      // Use TextTable::ColNum ??
      while (f. nextLine ())
      {
        ASSERT (! f. line. empty ());
        if (f. line [0] == '#')
          continue;
        const StringVector vec (f. line, '\t', true);
        const size_t i = genomeIds. find (vec [0]);
        if (i == no_index)
          odd++;
        else
        {
          const size_t j = alleleIds. add (vec [1]);
          ASSERT (j <= allele2genomes. size ());
          if (j == allele2genomes. size ())
          {
            allele2genomes << Vector<size_t> ();
            allele2genomes. back (). reserve (1000);  // PAR
          }
          ASSERT (j < allele2genomes. size ());
          allele2genomes [j] << i;
          genomes [i]. alleles << j;
        }
      }     
    }
    cout << "Odd genome-alleles: " << odd << '\n';

    MeanVar mv;
	  for (Genome& g : genomes)
	  {
	    g. alleles. sort ();
	    QC_ASSERT (g. alleles. isUniq ());
	    mv << (double) g. alleles. size ();
	  }
	  cout << "Distribution of genome alleles: " << mv << '\n';
	  
    if (threads_max == 1)
	  {
	    Progress prog (genomes. size (), 1);  // PAR
      FFOR (size_t, i, genomes. size ())
	    {
	      prog ();
	      processGenome (i, cutoff);
	    }
	  }
	  else
    {
      Vector<size_t> genomeIndexes;  genomeIndexes. reserve (genomes. size ());
      FFOR (size_t, i, genomes. size ())
        genomeIndexes << i;
      genomeIndexes. randomOrder ();
      vector<Notype> notypes;
  	  arrayThreads (false, false, processGenomes, genomeIndexes. size (), notypes, cref (genomeIndexes), cutoff);
  	}

    {
      OFStream f (outFName);
      TsvOut to (& f);
      to << "genome1" << "genome2" << "comp_match" << "comp_mismatch";
      to. newLn ();
      Progress prog (genomes. size (), 1000);  // PAR
      for (const Genome& g : genomes)
      {
        prog ();
        for (const Genome::Comp& comp : g. closeGenomes)
        {
          string n1 (g. pdt);
          string n2 (genomes [comp. genomeIndex]. pdt);
          ASSERT (n1 != n2);
          swapGreater (n1, n2);	  
          to << n1 << n2 << comp. commonAlleles << comp. diffAlleles;
          to. newLn ();
        }
      }
    }
  }  
};



}  // namespace



int main (int argc, 
          const char* argv[])
{
  ThisApplication app;
  return app. run (argc, argv);
}



