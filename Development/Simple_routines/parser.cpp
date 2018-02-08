//====================================================================================================================
//
// taken from Class and adapted by Boris Bolliet & Jens Chluba (Feb 2018)
    //
//====================================================================================================================

//====================================================================================================================
// Standards
//====================================================================================================================
#include <stdio.h>
#include <cstdlib>
#include <string.h>
#include "parser.h"

//====================================================================================================================
int parser_read_file(char *filename, struct file_content *pfc)
{
    FILE *inputfile;
    char line[_LINE_LENGTH_MAX_];
    int counter;
    int is_data;
    FileArg name;
    FileArg value;
    
    inputfile=fopen(filename,"r");
    
    counter = 0;
    while (fgets(line,_LINE_LENGTH_MAX_,inputfile) != NULL) {
        parser_read_line(line,&is_data,name,value);
        if (is_data == _TRUE_) counter++;
    }
    
    parser_init(pfc,counter,filename);
    
    rewind(inputfile);
    
    counter = 0;
    while (fgets(line,_LINE_LENGTH_MAX_,inputfile) != NULL) {
        parser_read_line(line,&is_data,name,value);
        if (is_data == _TRUE_) {
            strcpy(pfc->name[counter],name);
            strcpy(pfc->value[counter],value);
            pfc->read[counter]=_FALSE_;
            counter++;
        }
    }
    
    fclose(inputfile);
    
    return _SUCCESS_;
}

//====================================================================================================================
int parser_init(struct file_content *pfc, int size, char *filename)
{
    if (size > 0) {
        pfc->size=size;
        pfc->filename=(char *)malloc((strlen(filename)+1)*sizeof(char));
        strcpy(pfc->filename,filename);
        pfc->name=(FileArg *)malloc(size*sizeof(FileArg));
        pfc->value=(FileArg *)malloc(size*sizeof(FileArg));
        pfc->read=(short *)malloc(size*sizeof(short));
    }
    
    return _SUCCESS_;
}

//====================================================================================================================
int parser_free(struct file_content *pfc)
{
    if (pfc->size > 0) {
        free(pfc->name);
        free(pfc->value);
        free(pfc->read);
        free(pfc->filename);
    }
    
    return _SUCCESS_;
}

//====================================================================================================================
int parser_read_line(char *line, int *is_data, char *name, char *value)
{
    char *phash;
    char *pequal;
    char *left;
    char *right;
    
    // check that there is an '='
    pequal=strchr(line,'=');
    if (pequal == NULL) {*is_data = _FALSE_; return _SUCCESS_;}
    
    // if yes, check that there is not an '#' before the '='
    phash=strchr(line,'#');
    if ((phash != NULL) && (phash-pequal<2)) {*is_data = _FALSE_; return _SUCCESS_;}
    
    // get the name, i.e. the block before the '='
    left=line;
    while (left[0]==' ') left++;
    
    right=pequal-1;
    while (right[0]==' ') right--;
    
    if (right-left < 0) {*is_data = _FALSE_; return _SUCCESS_;}
    
    strncpy(name,left,right-left+1);
    name[right-left+1]='\0';
    
    // get the value, i.e. the block after the '='
    left = pequal+1;
    while (left[0]==' ') left++;
    
    if (phash == NULL) right = line+strlen(line)-1;
    else right = phash-1;
    
    while (right[0]<=' ') right--;
    
    if (right-left < 0) {*is_data = _FALSE_; return _SUCCESS_;}
    
    strncpy(value,left,right-left+1);
    value[right-left+1]='\0';
    
    *is_data = _TRUE_;
    
    return _SUCCESS_;
}

//====================================================================================================================
int parser_read_type(struct file_content *pfc, char *name, void *value, int *position, int *found, char type)
{
    int index;
    
    // intialize the 'found' flag to false
    *found = _FALSE_;

    // search parameter
    index=0;
    while ((index < pfc->size) && (strcmp(pfc->name[index], name) != 0)) index++;

    // if parameter not found, return with 'found' flag still equal to false
    if (index == pfc->size) return _SUCCESS_;

    // read parameter value. If this fails, return an error
    if(type=='i') sscanf(pfc->value[index], "%d",(int *)value);
    else if(type=='d') sscanf(pfc->value[index], "%lg", (double *)value);
    else if(type=='s') strcpy(*((FileArg *)value), pfc->value[index]);

    // if parameter read correctly, set 'found' flag to true, as well as the flag
    // associated with this parameter in the file_content structure
    *found = _TRUE_;
    pfc->read[index] = _TRUE_;

    // return position if requested
    *position = index;

    // if everything proceeded normally, return with 'found' flag equal to true
    return _SUCCESS_;
}

//====================================================================================================================
int parser_read_int(struct file_content *pfc, char *name, int *value, int *found)
{
    int position=0;
    return parser_read_type(pfc, name, (void *)value, &position, found, 'i');
}

int parser_read_double(struct file_content *pfc, char *name, double *value, int *found)
{
    int position=0;
    return parser_read_type(pfc, name, (void *)value, &position, found, 'd');
}

int parser_read_double_and_position(struct file_content *pfc, char *name, double *value, int *position, int *found)
{
    return parser_read_type(pfc, name, (void *)value, position, found, 'd');
}

int parser_read_string(struct file_content *pfc, char *name, FileArg *value, int *found)
{
    int position=0;
    return parser_read_type(pfc, name, (void *)value, &position, found, 's');
}

//====================================================================================================================
int parser_read_list_common_part(struct file_content *pfc, char *name, int *size, int *found)
{
    char *string;
    char *substring;

    // intialize the 'found' flag to false
    *found = _FALSE_;
    
    // search parameter
    int index=0;
    while ((index < pfc->size) && (strcmp(pfc->name[index],name) != 0)) index++;
    
    // if parameter not found, return with 'found' flag still equal to false
    if (index == pfc->size) return _SUCCESS_;
    
    // count number of comas and compute size = number of comas + 1
    int i = 0;
    string = pfc->value[index];
    do {
        i ++;
        substring = strchr(string,',');
        string = substring+1;
    } while(substring != NULL);
    
    *size = i;

    return index;
}

//====================================================================================================================
int parser_read_list_of_doubles(struct file_content *pfc, char *name, int *size, double **pointer_to_list, int *found)
{
    int index=parser_read_list_common_part(pfc, name, size, found);
    char *string, *substring;
    FileArg string_with_one_value;
    double *list;

    // free and re-allocate array of values
    list=(double *)malloc(*size*sizeof(double));
    *pointer_to_list = list;
    
    // read one double between each comas
    int i = 0;
    string = pfc->value[index];
    do {
        i ++;
        substring = strchr(string,',');
        if (substring == NULL) {
            strcpy(string_with_one_value,string);
        }
        else {
            strncpy(string_with_one_value,string,(substring-string));
            string_with_one_value[substring-string]='\0';
        }
        sscanf(string_with_one_value,"%lg",&(list[i-1]));
        string = substring+1;
    } while(substring != NULL);

    // if parameter read correctly, set 'found' flag to true, as well as the flag
    // associated with this parameter in the file_content structure
    *found = _TRUE_;
    pfc->read[index] = _TRUE_;

    // if everything proceeded normally, return with 'found' flag equal to true
    return _SUCCESS_;
}

//====================================================================================================================
int parser_read_list_of_integers(struct file_content *pfc, char *name, int *size, int **pointer_to_list, int *found)
{
    int index=parser_read_list_common_part(pfc, name, size, found);
    char *string, *substring;
    FileArg string_with_one_value;
    int *list;

    // free and re-allocate array of values
    list=(int *)malloc(*size*sizeof(int));
    *pointer_to_list = list;
    
    // read one integer between each comas
    int i = 0;
    string = pfc->value[index];
    do {
        i ++;
        substring = strchr(string,',');
        if (substring == NULL) {
            strcpy(string_with_one_value,string);
        }
        else {
            strncpy(string_with_one_value,string,(substring-string));
            string_with_one_value[substring-string]='\0';
        }
        sscanf(string_with_one_value,"%d",&(list[i-1]));
        string = substring+1;
    } while(substring != NULL);
    
    // if parameter read correctly, set 'found' flag to true, as well as the flag
    // associated with this parameter in the file_content structure
    *found = _TRUE_;
    pfc->read[index] = _TRUE_;
    
    // if everything proceeded normally, return with 'found' flag equal to true
    return _SUCCESS_;
}

//====================================================================================================================
int parser_read_list_of_strings(struct file_content *pfc, char *name, int *size, char **pointer_to_list, int *found)
{
    int index=parser_read_list_common_part(pfc, name, size, found);
    char *string, *substring;
    FileArg string_with_one_value;
    char *list;
    
    // free and re-allocate array of values
    list=(char *)malloc(*size*sizeof(FileArg));
    *pointer_to_list = list;
    
    // read one string between each comas
    int i = 0;
    string = pfc->value[index];
    do {
        i ++;
        substring = strchr(string,',');
        if (substring == NULL) {
            strcpy(string_with_one_value,string);
        }
        else {
            strncpy(string_with_one_value,string,(substring-string));
            string_with_one_value[substring-string]='\0';
        }
        strcpy(list+(i-1)*_ARGUMENT_LENGTH_MAX_,string_with_one_value);
        //Insert EOL character:
        *(list+i*_ARGUMENT_LENGTH_MAX_-1) = '\n';
        string = substring+1;
    } while(substring != NULL);
    
    // if parameter read correctly, set 'found' flag to true, as well as the flag
    // associated with this parameter in the file_content structure
    *found = _TRUE_;
    pfc->read[index] = _TRUE_;
    
    // if everything proceeded normally, return with 'found' flag equal to true
    return _SUCCESS_;
}

//====================================================================================================================
//====================================================================================================================
