// Author: Jens Chluba

/**
 * @file File.h
 * @brief Reads numbers out of plain-text data files laid out in columns.
 *
 * @warning **Dead code — nothing uses this.** Nowhere in CosmoTherm is an
 *          @ref inputFile created, and no file includes this header except its
 *          own `File.cpp`. Left lightly commented on purpose until someone
 *          decides to revive or delete it. To read a runfile, use parser.h
 *          instead.
 *
 * Declares @ref inputFile, a small reader for such files. The `read_*` functions
 * read a whole column, always starting from the top of the file. The `get_next*`
 * functions read one value at a time, carrying on from where the last read
 * stopped.
 */

#ifndef _File_
#define _File_

#include <stdlib.h>
#include <fstream>
#include <string>

using namespace std;

//==================================================================================================
// NOTE: nothing in CosmoTherm currently uses this class. File.h is included only by File.cpp
// itself. Data files and the runfile are read through parser_read_file() (parser.cpp) instead,
// and the frequency hierarchy tools open their own ifstreams. Kept in case it is wanted again.
//
// Worth knowing before spending time on it: the error message in inputFile::open() is in German
// and ends in exit(0), which reports success. Both would need fixing if the class is ever
// brought back into use, but neither can happen today because nothing calls it.
//==================================================================================================
class inputFile
{
private:
    ifstream file;
    long l, ir;
    double r;
    string str, nm;
    char ch;

    void getNchar(char* cstr, int N);

public:
    // Konstruktoren der Klasse File....
    inputFile (const string& name){ nm=name; open(name);}
    inputFile (const char* name){ nm=name; open(name);}
    inputFile (){};
    ~inputFile (){ file.close(); }

    void open(const char* name);
    void open(const string& name){nm=name; open(name.c_str());}
    void close(){ file.close(); return;}

    // Informationen ueber status....
    bool iseof(){ return file.eof(); }

    // Public functions....
    void read_xy(double x[], double y[], const long N);
    void read_cols(double x[], double y[], int colx, int coly, int ncols, const long N);
    void read_col(double x[], int colx, int ncols, const long N);
    void read_x(double x[], const long N);
    void read_y(double y[], const long N);

    double get_valN(const long NR);
    int get_intN(const long NR);
    string get_stringN(const long NR);
    double get_next();
    int get_next_int();
    char get_next_char();
    string get_next_string();
    string get_next_line();
};

#endif
