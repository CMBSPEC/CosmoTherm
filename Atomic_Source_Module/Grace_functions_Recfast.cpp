// Author: Jens Chluba

void add_vertical_line(string set, double x)
{
    GracePrintf((set+" point %10.16f, %10.16f").c_str(), x*(1.0-1.0e-10), -1.0e+10);
    GracePrintf((set+" point %10.16f, %10.16f").c_str(), x*(1.0        ),  1.0e+10);
    GracePrintf((set+" point %10.16f, %10.16f").c_str(), x*(1.0+1.0e-10), -1.0e+10);
    
    return;
}

//==================================================================================================
// grace output
//==================================================================================================
void prepare_Grace_Recfast()
{
    if (GraceOpenVA((char *)"xmgrace", 2048, "-geometry", "2880x15000", "-nosafe", "-noask", NULL) == -1)
	{
		cerr << " can't run grace " << endl; 
		exit(-1);
	}
	
    GracePrintf("PAGE SIZE 915, 692");

	//===============================================================
	// Send some initialization commands to Grace [G0]
	//===============================================================
    GracePrintf("LEGEND 0.2, 0.87");
    GracePrintf("LEGEND CHAR SIZE 1.1");
    
    GracePrintf("FOCUS G0");
    set_axis_label_fonts("G0", "1.2", "1.0");
    GracePrintf("XAXIS LABEL \" \"");
    GracePrintf("YAXIS LABEL \"\\xD\\1I\\s\\1x\\N\\4 [ Jy/sr ]\"");

	GracePrintf("view xmin 0.18");
	GracePrintf("view xmax 1.28");
    GracePrintf("view ymin 0.1");
    GracePrintf("view ymax 0.89");

    GracePrintf("world xmax 150.0");
    GracePrintf("world xmin 0.1");
    GracePrintf("world ymax 1.0e+10");
    GracePrintf("world ymin 1.0e-30");
    
	GracePrintf("XAXES SCALE LOGARITHMIC");
	GracePrintf("YAXES SCALE LOGARITHMIC");
	GracePrintf("TITLE SIZE 1.2");
	GracePrintf("SUBTITLE SIZE 0.95");
	
	GracePrintf("xaxis tick major 10");
	GracePrintf("xaxis tick minor 1");
	GracePrintf("yaxis tick major 1000");
	GracePrintf("yaxis tick minor 100");

    GracePrintf("xaxis ticklabel format power");
    GracePrintf("xaxis ticklabel prec 0");
    GracePrintf("yaxis ticklabel format power");
    GracePrintf("yaxis ticklabel prec 0");


	return;
}


//==================================================================================================
// output figure
//==================================================================================================
void output_Grace_Recfast_Lyc(double zi, double Tg, vector<double> &xarr,
                              vector<double> &I_in, vector<double> &I_eq, vector<double> &I_evolved)
{
    //==============================================================================================
    // preparations for G0
    //==============================================================================================
	GracePrintf("KILL G0.S0");
	GracePrintf("KILL G0.S1");
    GracePrintf("KILL G0.S2");
    GracePrintf("KILL G0.S3");
    GracePrintf("KILL G0.S4");
    GracePrintf("KILL G0.S5");
	//
	GracePrintf("G0.s0 LINEWIDTH 1.5");
    GracePrintf("G0.s0 LINESTYLE 1");
	GracePrintf("G0.s0 on");
    GracePrintf("G0.s0 LEGEND \"\\4Initial spectrum\"");
	//
	GracePrintf("G0.s1 COLOR 2");
	GracePrintf("G0.s1 LINESTYLE 3");
    GracePrintf("G0.s1 LINEWIDTH 1");
	GracePrintf("G0.s1 on");
    GracePrintf("G0.s1 LEGEND \"\\4Equilibrium spectrum\"");
    //
    GracePrintf("G0.s2 COLOR 4");
    GracePrintf("G0.s2 LINESTYLE 3");
    GracePrintf("G0.s2 LINEWIDTH 1");
    GracePrintf("G0.s2 on");
    GracePrintf("G0.s2 LEGEND \"\\4Evolved spectrum\"");
    //
    GracePrintf("G0.s3 COLOR 2");
    GracePrintf("G0.s3 LINESTYLE 3");
    GracePrintf("G0.s3 LINEWIDTH 2");
    GracePrintf("G0.s3 on");
    //if(print_sel=="DIx") GracePrintf("G0.s1 LEGEND \"\\4Temperature removed\"");
    //
    GracePrintf("G0.s4 COLOR 2");
    GracePrintf("G0.s4 LINESTYLE 2");
    GracePrintf("G0.s4 LINEWIDTH 1");
    GracePrintf("G0.s4 on");
    GracePrintf("G0.s4 LEGEND \"\\4Difference n-nin\"");
    //
    GracePrintf("G0.s5 COLOR 4");
    GracePrintf("G0.s5 LINESTYLE 3");
    GracePrintf("G0.s5 LINEWIDTH 1.5");
    GracePrintf("G0.s5 on");
    GracePrintf("G0.s5 LEGEND \"\\4Difference n-neq\"");


    for (int i = 0; i < (int)xarr.size(); i++)
	{
		double xxx=xarr[i];
        double DI_in=I_in[i];
        double DI_eq=I_eq[i];
        double DI_evol=I_evolved[i];

        GracePrintf("G0.s0 point %10.40f, %10.40f", xxx, DI_in);
        GracePrintf("G0.s1 point %10.40f, %10.40f", xxx, DI_eq);
        GracePrintf("G0.s2 point %10.40f, %10.40f", xxx, DI_evol);
        GracePrintf("G0.s3 point %10.40f, %10.40f", xxx, fabs(DI_evol-DI_in));
        GracePrintf("G0.s5 point %10.40f, %10.40f", xxx, fabs(DI_evol-DI_eq));
    }

    string command, dumstr;

    //==============================================================================================
    // Title with redshift info (just for Graph 0)
    //==============================================================================================
    GracePrintf("FOCUS G0");
    
    std::ostringstream strT, strTb;
    strT.precision(3);
    strTb.precision(3);
    
    command="TITLE \"\\4Recfast Solution for Ly-c distortion\"";
	GracePrintf(command.c_str());

    //GracePrintf("AUTOSCALE XAXES");
    //GracePrintf("AUTOSCALE YAXES");
    //GracePrintf("AUTOSCALE");

    add_vertical_line("g0.s4", 13.6*const_e/const_kB/Tg);
    add_vertical_line("g0.s4", 4*13.6*const_e/const_kB/Tg);

    //==============================================================================================
    // show redshift and other info as subtitle
    //==============================================================================================
    std::ostringstream strs;
    strs.precision(3);
    strs << scientific << zi;
    dumstr= strs.str();
    command="SUBTITLE \"\\1z\\0 = "+dumstr+" \"";
    //==============================================================================================
    
    GracePrintf(command.c_str());

    GracePrintf("redraw");

	return;
}			

//==================================================================================================
//==================================================================================================
