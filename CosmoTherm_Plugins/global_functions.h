// Author: Jens Chluba

#include<iostream>
#include<string>
#include<Cosmos.h>
#include<global_variables.h>
#include<fstream>

using namespace std;

void print_message(string mess);

void print_error(string mess);

void write_info(const Parameters_from_initfile &p, Cosmos &cosmos,
                double mu, double y, double Drho_rho,
                double nS, double n_run);