// checkPairs.cpp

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
*   Check the correctness of a set of pairs
*
*/


#undef NDEBUG

#include "common.hpp"
using namespace Common_sp;
#include "version.inc"

#include "common.inc"



namespace 
{
  
  
struct ThisApplication final : Application
{
  ThisApplication ()
    : Application ("Check the correctness of a set of pairs: item1 < item2; no duplicates")
    {
      version = VERSION;
  	  addPositional ("in", "tab-delimited file");
  	  addPositional ("col1", "Column 1 number, 1-based");
  	  addPositional ("col2", "Column 2 number, 1-based");
  	  addFlag ("tsv", "<in> is a tsv-file");
  	  addKey ("buf", "Buffer size (bytes, can end with K|M|G)", "1M");
    }



	void body () const final
	{
	  const string inFName =          getArg ("in");
	        size_t col1    = (size_t) arg2uint ("col1");
	        size_t col2    = (size_t) arg2uint ("col2");
	  const bool   tsv     =          getFlag ("tsv");
	  const streamsize bufSize =      getMem ("buf");

	  QC_ASSERT (col1 > 0);
	  QC_ASSERT (col2 > 0);
	  col1--;
	  col2--;
	  QC_ASSERT (col1 < col2);
	  
	  ASSERT (bufSize > 0);
	  
	  
    HashMap<string,StringVector> m ((size_t) bufSize);
    {
      LineInput f (inFName, max<uint> (1, 1000000));  // PAR
      f. setBuffer (bufSize);
      while (f. nextLine ())
      {
        if (   f. lineNum == 1
            && tsv
           )
          continue;
        const auto err = [&f] () { return " " + f. lineStr () + ":\n" + f. line; };
        const StringVector vec (f. line, '\t', true);
        if (col2 >= vec. size ())
          throw runtime_error ("col2 is outside of" + err ());
        if (vec [col1] >= vec [col2])
          throw runtime_error ("col1 >= col2 in" + err ());
        m [vec [col1]] << std::move (vec [col2]);
      }
    }
    
    {
      Progress prog (m. size (), 1000);  // PAR
      for (const auto& it : m)
      {
        prog (it. first);
        const StringVector& vec = it. second;
        unordered_set<string> hs (vec. size ());      
        for (const string& s : vec)
          if (! hs. insert (std::move (s)). second)
            throw runtime_error ("Duplicate (col1, col2): " + it. first + ", " + s);
      }
    }
        
    
    Common_sp::exit (0);
	}
};



}  // namespace




int main (int argc, 
          const char* argv[])
{
  ThisApplication app;
  return app. run (argc, argv);
}



