// fstream_test.cpp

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
*   fstream test
*
*/

#undef NDEBUG

#include "common.hpp"
using namespace Common_sp;
#include "version.inc"

#include "common.inc"



namespace
{


constexpr size_t BUFFER_SIZE = 1024 * 1024 * 8;  // PAR
//size_t iter_count = 0;



#if 0
void test_write (const char data [], 
                 char const* const file, 
                 char const* const message)
{
	const Chronometer_Wallclock_OnePass cop (message, cerr, false);  
  {
    basic_ofstream<char, char_traits<char>> ofile (file, ios::binary);
    size_t n = 0;
    FOR (size_t, i, iter_count)
    {
      ofile. write (data, BUFFER_SIZE);
      n += BUFFER_SIZE;
    }
    cout << "Bytes written: " << n << endl;
  }
}
#endif



void test_read (char data [], 
                const string &fName,
                ios_base::openmode mode,
                char const* const message)
{
	const Chronometer_Wallclock_OnePass cop (message, cerr, false);  
	{
    basic_ifstream<char, char_traits<char>> ifile (fName. c_str (), mode);
  //ifile.rdbuf()->pubsetbuf(buf, 4096);  ??
    streamsize n = 0;
    while (! ifile. eof ())
    {
      ifile. read (data, BUFFER_SIZE);
      n += ifile. gcount ();
    }
    cout << n << ' ';
  }
}



struct ThisApplication final : Application
// From: https://github.com/microsoft/STL/issues/817
{
//static constexpr const char* fName {"io_char.dat"};
  
  ThisApplication ()
    : Application ("fstream test")
  	{
      version = VERSION;
      addPositional ("in", "Input file");
    //addPositional ("iter", "Iterations count (e.g., 100)");
      addFlag ("li", "LineInput only");
  	}
  	
  	
 
	void body () const final
	{
	  const string fName      =          getArg ("in");
	             //iter_count = (size_t) arg2uint ("iter");
	  const bool liP = getFlag ("li");
	  
	  
	  if (! liP)
	  {
	    {
        auto data = new char [BUFFER_SIZE];      
        FOR (size_t, i, BUFFER_SIZE)
          data [i] = '\n';
  
    	  {
        //test_write (data, fName, "Write to basic_ofstream<char>");
          test_read  (data, fName, ios_base::in, "basic_ifstream<char> (read)");  
          test_read  (data, fName, ios::binary,  "basic_ifstream<char> (read, binary)");  // !
        }
    
        {
        	const Chronometer_Wallclock_OnePass cop ("basic_ifstream<char> (get, binary)", cerr, false);  
          basic_ifstream<char, char_traits<char>> ifile (fName. c_str (), ios::binary);
          ifile.rdbuf()->pubsetbuf (data, BUFFER_SIZE);  
          size_t n = 0;
          while (! ifile. eof ())
          {      
            ifile. get ();
            n++;
          }
          cout << n << ' ';
        }
  
        delete [] data;
      }
      

      constexpr size_t buf_size = BUFFER_SIZE * 50;  // PAR
      auto buf = new char [buf_size];   
  
      {
        const Chronometer_Wallclock_OnePass cop ("basic_ifstream<char>", cerr, false);
        basic_ifstream<char, char_traits<char>> f (fName. c_str ());
        size_t n = 0;
        while (f. get () != EOF)
          n++;
        ASSERT (f. eof ());
        cout << n << ' ';
      }
      
      {
        const Chronometer_Wallclock_OnePass cop ("basic_ifstream<char>: binary", cerr, false);
        basic_ifstream<char, char_traits<char>> f (fName. c_str (), ios::binary);
        size_t n = 0;
        while (f. get () != EOF)
          n++;        
        ASSERT (f. eof ());
        cout << n << ' ';
      }
      
      {
        const Chronometer_Wallclock_OnePass cop ("FILE", cerr, false);
        FILE* f = fopen (fName. c_str (), "r");
        size_t n = 0;
        while (fgetc (f) != EOF)
          n++;
        ASSERT (feof (f));
        fclose (f);
        cout << n << ' ';
      }    
  
      {
        const Chronometer_Wallclock_OnePass cop ("FILE: buf", cerr, false);
        FILE* f = fopen (fName. c_str (), "r");
        setbuffer (f, buf, buf_size);
        size_t n = 0;
        while (fgetc (f) != EOF)
          n++;
        ASSERT (feof (f));
        fclose (f);
        cout << n << ' ';
      }    
  
      {
        const Chronometer_Wallclock_OnePass cop ("ifstream", cerr, false);
        ifstream f (fName);
        size_t n = 0;
        while (f. get () != EOF)
          n++;
        ASSERT (f. eof ());
        cout << n << ' ';
      }    
  
      {
        const Chronometer_Wallclock_OnePass cop ("ifstream: buf", cerr, false);
        ifstream f (fName);
        f. rdbuf () -> pubsetbuf (buf, buf_size);
        size_t n = 0;
        while (f. get () != EOF)
          n++;
        ASSERT (f. eof ());
        cout << n << ' ';
      }    
      
      {
        const Chronometer_Wallclock_OnePass cop ("ifstream: getline()", cerr, false);
        ifstream f (fName);
        size_t n = 0;
        string line;
        do
        {
          getline (f, line);
          n += line. size () + 1;
        }
        while (! f. eof ());
        cout << n << ' ';
      }    
  
      {
        const Chronometer_Wallclock_OnePass cop ("ifstream: buf, getline()", cerr, false);  // !
        ifstream f (fName);
        f. rdbuf () -> pubsetbuf (buf, buf_size);
        size_t n = 0;
        string line;
        do
        {
          getline (f, line);
          n += line. size () + 1;
        }
        while (! f. eof ());
        cout << n << ' ';
      }    
  
      {
        const Chronometer_Wallclock_OnePass cop ("istream", cerr, false);
        ifstream f (fName);
        istream* is = & f;
        size_t n = 0;
        string line;
        do
        {
          getline (*is, line);
          n += line. size () + 1;
        }
        while (! is->eof ());
        cout << n << ' ';
      }    

      cout << endl;
    }

    {
      const Chronometer_Wallclock_OnePass cop ("LineInput", cerr, false);
      size_t n = 0;
      {
        LineInput f (fName, 1000000);  // PAR
        f. setBuffer (1024 * 1024 * 1024);  // PAR
        while (f. nextLine ())
          n += f. line. size () + 1;
      }
      cout << n << ' ';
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



