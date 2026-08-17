//====================================================================================================================
//
// simple parser written by Boris Bolliet and Jens Chluba (Feb 2018). This was motivated by a parser from Class.
//
// Purpose: read parameters with given identifier from parameter file. It is assumed that the entry is written in the
//          form 'id-string = entry'. Lines starting with '#' and empty lines are omitted. For entries of the form
//          'id-string = entry entry2' the read functions currently only account for the first entry.
//
//====================================================================================================================
// 23.04.2018: overcame problem with variable names appearing after '#' with was not at beginning of line

/**
 * @file parser.h
 * @brief Reads settings out of a plain-text parameter file (the runfile).
 *
 * This is the front door for every run: the `.ini` runfile is loaded once into a
 * @ref file_content, and each setting is then pulled out by name with
 * parser_read(). See `runfiles/parameters-ref.ini` for the keys themselves and
 * what they may be set to.
 *
 * The file format is one setting per line, written as `key = value`. Blank lines
 * and lines starting with `#` are ignored.
 *
 * If one line holds several values after the `=`, a single-value read takes the 
 * first of them. If the same key is written on more than one line, the last 
 * of those lines wins.
 *
 * Reading a key never fails. If the key is not in the file, your variable keeps
 * whatever value it already had and the `found` flag is set to false. This is how
 * defaults work: give the variable its default first, then try to read over it.
 */

#ifndef PARSER_H
#define PARSER_H

#include <string>
#include <vector>
#include "routines.h"

using namespace std;

/**
 * @brief A parameter file held in memory, ready to be read from.
 *
 * Produced by parser_read_file() and then passed to every read function. It is
 * the file with the comments and blank lines already taken out, so the read
 * functions only ever see lines that could hold a setting.
 */
struct file_content
{
    vector<string> lines;   ///< The usable lines of the file, comments and blanks removed.
    string filename;        ///< Path the file was read from, kept for error messages.
};

//====================================================================================================================
/**
 * @brief Load a parameter file into memory.
 *
 * Reads the file line by line, keeping only the lines that could hold a setting:
 * blank lines and lines starting with `#` are dropped, and on the lines that are
 * kept, anything from a `#` onwards is cut off so trailing comments do not end up
 * in a value.
 *
 * @param filename    Path to the parameter file.
 * @param pfc         Output, we pass an epmpty one and the function fills this in.
 *                    Note, it *adds* to any lines already there rather than
 *                    replacing them, while the filename is overwritten. Reusing
 *                    one without calling parser_free() first therefore mixes two
 *                    files together under the second file's name.
 * @param show_lines  If true, print every kept line to screen (useful for checking
 *                    what the parser actually sees).
 * @return Always 0.
 *
 * @note If the file cannot be opened this prints an error and stops the program.
 */
int parser_read_file(string filename, struct file_content &pfc, bool show_lines=0);

/**
 * @brief Release the lines held by a @ref file_content once the run is set up.
 * @param pfc  The parameter file to empty. The stored filename is kept.
 * @return Always 0.
 */
int parser_free(struct file_content &pfc);

/**
 * @brief Read a single value for the key `var_id`.
 *
 * Looks for a line of the form `var_id = value` and converts the value to the
 * type of `val`. The key must be at the very start of the line, so a key name
 * appearing inside some other setting's value is not picked up by mistake. Note
 * this counts indentation too: a line with even one space before the key is
 * silently ignored.
 * Only the first word after the `=` is used; anything further along the line is
 * ignored. If the key appears more than once, the last one in the file wins.
 *
 * @param pfc         The loaded parameter file.
 * @param var_id      Key to look for.
 * @param val         Set to the value read. Left untouched if the key is absent,
 *                    so give it your default before calling.
 * @param found       Set to true only if the key was found.
 * @param show_entry  If true, print the key and the value that was read.
 * @return Always 0 — check `found` to see whether anything was read.
 */
int parser_read(const struct file_content &pfc, string var_id, int &val, bool &found, bool show_entry=0);

/// @brief Same as the parser_read() above, but reads the value as a `double`.
int parser_read(const struct file_content &pfc, string var_id, double &val, bool &found, bool show_entry=0);

/// @brief Same as the parser_read() above, but reads the value as a `string`.
int parser_read(const struct file_content &pfc, string var_id, string &val, bool &found, bool show_entry=0);

/**
 * @brief Read a value that may contain spaces, such as a path or a label.
 *
 * Same idea as parser_read(), but takes everything after the `=` rather than
 * stopping at the first space. Unlike parser_read() the key does not have to be
 * at the start of the line.
 *
 * @param pfc         The loaded parameter file.
 * @param var_id      Key to look for.
 * @param val         Set to the rest of the line after the `=`. Left untouched if
 *                    the key is absent.
 * @param found       Set to true only if the key was found.
 * @param show_entry  If true, print the key and the value that was read.
 * @return Always 0
 */
int parser_read_fullstring(const struct file_content &pfc, string var_id, string &val,
                           bool &found, bool show_entry=0);

/**
 * @brief Read a list of numbers written on one line, separated by spaces.
 *
 * For a setting such as `key = 1.0 2.0 3.0`. The vector is cleared first, so
 * whatever it held before is lost whether or not the key is found.
 *
 * @param pfc         The loaded parameter file.
 * @param var_id      Key to look for.
 * @param dvals       Filled with the values read, in file order.
 * @param found       Set to true only if the key was found.
 * @param show_entry  If true, print the key and the whole list.
 * @return Always 0.
 *
 * A value that repeats the one immediately before it is skipped, so
 * `key = 1.0 1.0 2.0` gives two entries, not three. Write repeated values apart
 * from each other if you need them all.
 */
// #todo the skipping of immediately-repeated values above looks unintended: a list
// setting should keep the values it was given. Same in the vector<string> version.
int parser_read(const struct file_content &pfc, string var_id, vector<double> &dvals,
                bool &found, bool show_entry=0);

/**
 * @brief Read a list of words written on one line, separated by spaces.
 *
 * The string version of the list read above, and it drops immediately repeated
 * entries in the same way.
 *
 * @param pfc         The loaded parameter file.
 * @param var_id      Key to look for.
 * @param svals       Filled with the words read, in file order.
 * @param found       Set to true only if the key was found.
 * @param show_entry  If true, print the key and the whole list.
 * @return Always 0.
 */
int parser_read(const struct file_content &pfc, string var_id, vector<string> &svals,
                bool &found, bool show_entry=0);

/**
 * @brief Read one setting that may be written under either of two key names.
 *
 * Used where a setting has an old name and a new one, or two spellings, and both
 * should keep working. Each key is looked up in turn and whichever is present
 * sets `val`.
 *
 * @param pfc         The loaded parameter file.
 * @param var_id_1    First accepted key name.
 * @param var_id_2    Second accepted key name.
 * @param val         Set to the value read. Left untouched if neither key is present.
 * @param found_1     Set to true if `var_id_1` was found.
 * @param found_2     Set to true if `var_id_2` was found.
 * @param show_entry  If true, print each key that was read.
 * @return Always 0.
 *
 * @note Giving both keys in the runfile is an error and stops the run — the point
 *       is that there is one setting, so only one name for it should appear.
 *       Neither key being present is fine: both flags come back false and the
 *       caller's default stands.
 */
int parser_dual_read(const struct file_content &pfc, string var_id_1, string var_id_2,
                     int &val, bool &found_1, bool &found_2, bool show_entry);

/// @brief Same as the parser_dual_read() above, but reads the value as a `double`.
int parser_dual_read(const struct file_content &pfc, string var_id_1, string var_id_2,
                     double &val, bool &found_1, bool &found_2, bool show_entry);

/// @brief Same as the parser_dual_read() above, but reads the value as a `string`.
int parser_dual_read(const struct file_content &pfc, string var_id_1, string var_id_2,
                     string &val, bool &found_1, bool &found_2, bool show_entry);


#endif

//====================================================================================================================
//====================================================================================================================
