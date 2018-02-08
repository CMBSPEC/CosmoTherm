//====================================================================================================================
//
// taken from Class and adapted by Boris Bolliet & Jens Chluba (Feb 2018)
//
//====================================================================================================================
#ifndef __PARSER__
#define __PARSER__

#define _TRUE_ 1                    // < integer associated to true statement
#define _FALSE_ 0                   // < integer associated to false statement
#define _SUCCESS_ 0                 // < integer returned after successful call of a function
#define _FAILURE_ 1                 // < integer returned after failure in a function

#define _LINE_LENGTH_MAX_ 1024     // < size of the string read in each line of the file (extra characters omitted)
#define _ARGUMENT_LENGTH_MAX_ 1024 // < maximum size of each argument (name or value), including the final null character
#define _ERRORMSGSIZE_ 2048        // < generic error messages are cut beyond this number of characters
#define _FILENAMESIZE_ 256         // < size of the string read in each line of the file (extra characters omitted)

typedef char ErrorMsg[_ERRORMSGSIZE_]; // < Generic error messages (there is such a field in each structure)
typedef char FileName[_FILENAMESIZE_];
typedef char FileArg[_ARGUMENT_LENGTH_MAX_];

//====================================================================================================================
// after reading a given file, all relevant information stored in this structure, in view of being processed later
//====================================================================================================================
struct file_content {
  char *filename;
  int size;
  FileArg *name;              // < list of (size) names
  FileArg *value;             // < list of (size) values
  short *read;                // < set to _TRUE_ if this parameter is effectively read
};

//====================================================================================================================
int parser_read_file(char *filename, struct file_content *pfc);

int parser_init(struct file_content *pfc, int size, char *filename);
int parser_free(struct file_content *pfc);

int parser_read_line(char *line, int *is_data, char *name, char *value);

int parser_read_int(struct file_content *pfc, char *name, int *value, int *found);
int parser_read_double(struct file_content *pfc, char *name, double *value, int *found);
int parser_read_double_and_position(struct file_content *pfc, char *name, double *value, int *position, int *found);
int parser_read_string(struct file_content *pfc, char *name, FileArg *value, int *found);

int parser_read_list_of_doubles(struct file_content *pfc, char *name, int *size, double **pointer_to_list, int *found);
int parser_read_list_of_integers(struct file_content *pfc, char *name, int *size, int **pointer_to_list, int *found);
int parser_read_list_of_strings(struct file_content *pfc, char *name, int *size, char **pointer_to_list, int *found);

#endif

//====================================================================================================================
//====================================================================================================================
