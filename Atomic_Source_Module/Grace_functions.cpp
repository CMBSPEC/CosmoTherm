// Author: Jens Chluba

//==================================================================================================
// support for grace
//==================================================================================================
#include <grace_np.h>

//==================================================================================================
// set x and y axis label and tick sizes
//==================================================================================================
void set_axis_label_fonts(string focused_graph,
                          string sizelabel,
                          string size_ticklabel)
{
    string command ="FOCUS "+focused_graph;
    GracePrintf(command.c_str());
    command ="YAXIS LABEL CHAR SIZE "+sizelabel;
    GracePrintf(command.c_str());
    command ="YAXIS TICKLABEL CHAR SIZE "+size_ticklabel;
    GracePrintf(command.c_str());
    command ="XAXIS LABEL CHAR SIZE "+sizelabel;
    GracePrintf(command.c_str());
    command ="XAXIS TICKLABEL CHAR SIZE "+size_ticklabel;
    GracePrintf(command.c_str());

    command ="XAXIS LABEL PLACE SPEC";
    GracePrintf(command.c_str());
    command ="XAXIS LABEL PLACE 0.000000, 0.06500";
    GracePrintf(command.c_str());
    command ="YAXIS LABEL PLACE SPEC";
    GracePrintf(command.c_str());
    command ="YAXIS LABEL PLACE 0.000000, 0.15000";
    GracePrintf(command.c_str());

    return;
}

//==================================================================================================
// grace output
//==================================================================================================
void prepare_Grace()
{
    if (GraceOpenVA((char *)"xmgrace", 2048, "-geometry", "2880x15000", "-nosafe", "-noask", NULL) == -1)
	{
		cerr << " can't run grace " << endl; 
		exit(-1);
	}
	
    GracePrintf("PAGE SIZE 915, 692");
    GracePrintf("ARRANGE(2, 1, 0.12, 0.1, 0.08)");

	//===============================================================
	// Send some initialization commands to Grace [G0]
	//===============================================================
    GracePrintf("LEGEND 0.2, 0.87");
    GracePrintf("LEGEND CHAR SIZE 1.1");
    
    GracePrintf("FOCUS G0");
    set_axis_label_fonts("G0", "1.2", "1.0");
    GracePrintf("XAXIS LABEL \" \"");
    GracePrintf("YAXIS LABEL \"\\xD\\1I\\s\\1x\\N\\4 [ Jy/sr ]\"");

	GracePrintf("world xmax 150.0");
	GracePrintf("world xmin 0.0001");
	GracePrintf("world ymax  2.0e-3");
	GracePrintf("world ymin -1.5e-3");
	GracePrintf("view xmin 0.18");
	GracePrintf("view xmax 1.28");
    GracePrintf("view ymin 0.51");
    GracePrintf("view ymax 0.89");

    GracePrintf("world ymax  4.00001e-9");
    GracePrintf("world ymin -1.0e-8");
    
	GracePrintf("XAXES SCALE LOGARITHMIC");
	GracePrintf("YAXES SCALE NORMAL");
	//GracePrintf("YAXES SCALE LOGARITHMIC");
	GracePrintf("TITLE SIZE 1.2");
	GracePrintf("SUBTITLE SIZE 0.95");
	
	GracePrintf("xaxis tick major 10");
	GracePrintf("xaxis tick minor 1");
	GracePrintf("yaxis tick major 10");
	GracePrintf("yaxis tick minor 1");

	GracePrintf("xaxis tick major 10");
	GracePrintf("xaxis tick minor 1");
	GracePrintf("yaxis tick major 2.0e-9");
	GracePrintf("yaxis tick minor 1.0e-9");    

    GracePrintf("xaxis ticklabel format power");
    GracePrintf("xaxis ticklabel prec 0");
    GracePrintf("xaxis ticklabel off");
    GracePrintf("yaxis ticklabel format scientific");
    GracePrintf("yaxis ticklabel prec 1");

	//===============================================================
	// Send some initialization commands to Grace [G1]
	//===============================================================
    GracePrintf("FOCUS G1");
	GracePrintf("XAXIS LABEL \"\\1x\"");
	GracePrintf("YAXIS LABEL \"\\xD\\1T\\s\\xg\\N /\\1T\\s\\xg\"");
    set_axis_label_fonts("G1", "1.2", "1.0");

	GracePrintf("view xmin 0.18");
	GracePrintf("view xmax 1.28");
    GracePrintf("view ymin 0.09");
    GracePrintf("view ymax 0.47");

	GracePrintf("XAXES SCALE LOGARITHMIC");
	GracePrintf("YAXES SCALE NORMAL");
	//GracePrintf("YAXES SCALE LOGARITHMIC");
	GracePrintf("TITLE SIZE 1.2");

	//===============================================================
	// normal setting
	//===============================================================
	GracePrintf("world xmax 150.0");
	GracePrintf("world xmin 0.0001");
	GracePrintf("world ymax  2.0e-3");
	GracePrintf("world ymin -1.5e-3");
    
    GracePrintf("xaxis tick major 10");
	GracePrintf("xaxis tick minor 1");
	GracePrintf("yaxis tick major 10");
	GracePrintf("yaxis tick minor 1");

    GracePrintf("xaxis ticklabel format power");
    GracePrintf("xaxis ticklabel prec 0");
    
    GracePrintf("xaxis tick major color 7");
    GracePrintf("xaxis tick major linewidth 1.0");
    GracePrintf("xaxis tick major linestyle 1");
    GracePrintf("xaxis tick major grid on");

    GracePrintf("xaxis tick minor color 7");
    GracePrintf("xaxis tick minor linewidth 1.0");
    GracePrintf("xaxis tick minor linestyle 3");
    GracePrintf("xaxis tick minor grid on");

    GracePrintf("yaxis ticklabel format scientific");
    GracePrintf("yaxis ticklabel prec 1");

    GracePrintf("yaxis tick major color 7");
    GracePrintf("yaxis tick major linewidth 1.0");
    GracePrintf("yaxis tick major linestyle 1");
    GracePrintf("yaxis tick major grid on");
    
    GracePrintf("yaxis tick minor color 7");
    GracePrintf("yaxis tick minor linewidth 1.0");
    GracePrintf("yaxis tick minor linestyle 3");
    GracePrintf("yaxis tick minor grid on");

	//===============================================================
	// setting for movie
	//===============================================================    
    GracePrintf("world xmax 150.0");
	GracePrintf("world xmin 0.0001");
	GracePrintf("world ymax  9.0e-8");
	GracePrintf("world ymin -6.00001e-8");
    
    GracePrintf("xaxis tick major 10");
	GracePrintf("xaxis tick minor 1");
	GracePrintf("yaxis tick major 2.0e-8");
	GracePrintf("yaxis tick minor 1.0e-8");    

	return;
}


//==================================================================================================
// output figure
//==================================================================================================
void output_Grace(double zout, double Tg, double Te, vector<double> &xarr, vector<double> &yarr)
{
    //==============================================================================================
    // preparations for G0
    //==============================================================================================
	GracePrintf("KILL G0.S0");
	GracePrintf("KILL G0.S1");
	//
	GracePrintf("G0.s0 LINEWIDTH 1.5");
    GracePrintf("G0.s0 LINESTYLE 1");
	GracePrintf("G0.s0 on");
    //if(print_sel=="DIx") GracePrintf("G0.s0 LEGEND \"\\4Total Signal\"");
	//
	GracePrintf("G0.s1 COLOR 2");
	GracePrintf("G0.s1 LINESTYLE 3");
    GracePrintf("G0.s1 LINEWIDTH 1");
	GracePrintf("G0.s1 on");
    //if(print_sel=="DIx") GracePrintf("G0.s1 LEGEND \"\\4Temperature removed\"");
	
    //==============================================================================================
    // preparations for G1
    //==============================================================================================
	GracePrintf("KILL G1.S0");
	GracePrintf("KILL G1.S1");
	//
	GracePrintf("G1.s0 LINEWIDTH 1.5");
	GracePrintf("G1.s0 on");
	//
	GracePrintf("G1.s1 COLOR 1");
	GracePrintf("G1.s1 LINESTYLE 1");
	GracePrintf("G1.s1 on");

    for (int i = 0; i < (int)xarr.size(); i++)
	{
		double xxx=xarr[i];
        double DI=yarr[i];
        
        GracePrintf("G0.s0 point %10.40f, %10.40f", xxx, DI);
        GracePrintf("G0.s1 point %10.40f, %10.40f", xxx, DI/2);

        GracePrintf("G1.s0 point %10.40f, %10.40f", xxx, DI);
        GracePrintf("G1.s1 point %10.40f, %10.40f", xxx, DI*2);
    }

    string command, dumstr;

    //==============================================================================================
    // Title with redshift info (just for Graph 0)
    //==============================================================================================
    GracePrintf("FOCUS G0");
    
    std::ostringstream strT, strTb;
    strT.precision(3);
    strTb.precision(3);
    
    command="TITLE \"\\4Test title\"";
	GracePrintf(command.c_str());
    
    //==============================================================================================
    // show redshift and other info as subtitle
    //==============================================================================================
    std::ostringstream strs;
	strs.precision(3);
	strs << scientific << zout;
	dumstr= strs.str();
    command="SUBTITLE \"\\1z\\0 = "+dumstr+"   ||   ";

	strs.str("");
    strs << scientific << Te/Tg-1.0; // == Te/Tg-1
	dumstr=strs.str();
    command+="\\xD\\1T\\s\\0e\\N / \\1T\\s\\xg\\N\\0 = "+dumstr;
    
    command+="\"";
    //==============================================================================================

	GracePrintf(command.c_str());
    GracePrintf("AUTOSCALE YAXES");
    
	GracePrintf("FOCUS G1");
    GracePrintf("AUTOSCALE YAXES");

	GracePrintf("redraw");
		
	//wait_f_r();

	return;
}			

//==================================================================================================
//==================================================================================================
