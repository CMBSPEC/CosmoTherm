//==================================================================================================
// support for grace
//==================================================================================================
#include <grace_np.h>

//string print_sel="mu";
string print_sel="DIx";

bool remove_DT=0;
bool auto_scale_full=1;
bool small_canvas=0;

//==================================================================================================
// set x and y axis label and tick sizes
//==================================================================================================
void set_axis_label_fonts(string focused_graph,
                          string sizelabel,
                          string size_ticklabel)
{
    GracePrintf(("FOCUS "+focused_graph).c_str());
    GracePrintf(("YAXIS LABEL CHAR SIZE "+sizelabel).c_str());
    GracePrintf(("YAXIS TICKLABEL CHAR SIZE "+size_ticklabel).c_str());
    GracePrintf(("XAXIS LABEL CHAR SIZE "+sizelabel).c_str());
    GracePrintf(("XAXIS TICKLABEL CHAR SIZE "+size_ticklabel).c_str());

    GracePrintf("XAXIS LABEL PLACE SPEC");
    GracePrintf("XAXIS LABEL PLACE 0.000000, 0.0700");
    GracePrintf("YAXIS LABEL PLACE SPEC");
    GracePrintf("YAXIS LABEL PLACE 0.000000, 0.15000");

    return;
}

void set_axis_label(string focused_graph, string axis, string label)
{
    GracePrintf(("FOCUS "+focused_graph).c_str());
    string command="";
    if(axis=="x") command ="XAXIS LABEL \""+label+"\"";
    if(axis=="y") command ="YAXIS LABEL \""+label+"\"";
    GracePrintf(command.c_str());
    
    return;
}

void set_grid_lines(string focused_graph, string axis)
{
    GracePrintf(("FOCUS "+focused_graph).c_str());
    
    string str="";
    if(axis=="x") str="xaxis ";
    if(axis=="y") str="yaxis ";

    GracePrintf((str+"tick major color 7").c_str());
    GracePrintf((str+"tick major linewidth 1.0").c_str());
    GracePrintf((str+"tick major linestyle 1").c_str());
    GracePrintf((str+"tick major grid on").c_str());
    
    GracePrintf((str+"tick minor color 7").c_str());
    GracePrintf((str+"tick minor linewidth 1.0").c_str());
    GracePrintf((str+"tick minor linestyle 3").c_str());
    GracePrintf((str+"tick minor grid on").c_str());
    
    return;
}

void add_vertical_line(string set, double x, double xmin=-1.0e+10, double xmax=1.0e+10)
{
    GracePrintf((set+" point %10.16f, %10.16f").c_str(), x*(1.0-1.0e-10),  xmin);
    GracePrintf((set+" point %10.16f, %10.16f").c_str(), x*(1.0        ),  xmax);
    GracePrintf((set+" point %10.16f, %10.16f").c_str(), x*(1.0+1.0e-10),  xmin);
    
    return;
}

//==================================================================================================
// grace output for high frequency injection case
//==================================================================================================
void prepare_Grace_high_frequency(double xmax)
{
    GracePrintf("ARRANGE(2, 2, 0.12, 0.1, 0.08)");
    
    //===============================================================
    //
    // Send some initialization commands to Grace [G0]
    //
    //===============================================================
    GracePrintf("FOCUS G0");
    GracePrintf("LEGEND 0.2, 0.87");
    GracePrintf("LEGEND CHAR SIZE 1.0");
    GracePrintf("TITLE SIZE 1.");
    GracePrintf("SUBTITLE SIZE 0.75");
    
    set_axis_label_fonts("G0", "1.2", "1.0");
    set_axis_label("G0", "x", "");                                // empty
    set_axis_label("G0", "y", "\\xD\\1I\\s\\1x\\N\\4 [ Jy/sr ]"); // DI [ Jy/sr ]
    
    //===============================================================
    // overall setup for G0
    //===============================================================
    GracePrintf("world xmax 150");
    GracePrintf("world xmin 0.0001");
    GracePrintf("world ymax  2.0e-6");
    GracePrintf("world ymin -2.0e-6");
    
    GracePrintf("view xmin 0.200000");
    GracePrintf("view xmax 0.800000");
    GracePrintf("view ymin 0.480000");
    GracePrintf("view ymax 0.850000");
    
    //===============================================================
    // setting for axis and scaling
    //===============================================================
    GracePrintf("XAXES SCALE LOGARITHMIC");
    GracePrintf("YAXES SCALE NORMAL");
    //GracePrintf("YAXES SCALE LOGARITHMIC");
    
    GracePrintf("xaxis tick major 10");
    GracePrintf("xaxis tick minor 1");
    GracePrintf("yaxis tick major 2.0e-6");
    GracePrintf("yaxis tick minor 1.0e-6");
    
    GracePrintf("xaxis ticklabel format power");
    GracePrintf("xaxis ticklabel prec 0");
    GracePrintf("xaxis ticklabel on");
    set_grid_lines("G0", "x");
    
    GracePrintf("yaxis ticklabel format scientific");
    GracePrintf("yaxis ticklabel prec 1");
    set_grid_lines("G0", "y");
    
    //===============================================================
    //
    // Send some initialization commands to Grace [G1]
    //
    //===============================================================
    GracePrintf("FOCUS G1");
    GracePrintf("LEGEND 0.2, 0.87");
    GracePrintf("LEGEND CHAR SIZE 1.0");
    GracePrintf("TITLE SIZE 1.2");
    GracePrintf("SUBTITLE SIZE 0.95");
    
    set_axis_label_fonts("G1", "1.2", "1.0");
    set_axis_label("G1", "x", "\\1x = h\\xn\\0/\\1kT\\s\\xg");    // x = hnu/kTg
    set_axis_label("G1", "y", "\\xD\\1T\\s\\xg\\N /\\1T\\s\\xg"); // DT/Tg
    
    //===============================================================
    // overall setup for G1
    //===============================================================
    GracePrintf("world xmax 150.0");
    GracePrintf("world xmin 0.0001");
    GracePrintf("world ymax  2.0e-6");
    GracePrintf("world ymin -2.0e-6");
    
    GracePrintf("view xmin 0.20000");
    GracePrintf("view xmax 0.80000");
    GracePrintf("view ymin 0.150000");
    GracePrintf("view ymax 0.400000");
    
    //===============================================================
    // setting for axis and scaling
    //===============================================================
    GracePrintf("XAXES SCALE LOGARITHMIC");
    GracePrintf("YAXES SCALE NORMAL");
    //GracePrintf("YAXES SCALE LOGARITHMIC");
    
    GracePrintf("xaxis tick major 10");
    GracePrintf("xaxis tick minor 1");
    GracePrintf("yaxis tick major 2.0e-6");
    GracePrintf("yaxis tick minor 1.0e-6");
    
    GracePrintf("xaxis ticklabel format power");
    GracePrintf("xaxis ticklabel prec 0");
    set_grid_lines("G1", "x");
    
    GracePrintf("yaxis ticklabel format scientific");
    GracePrintf("yaxis ticklabel prec 1");
    set_grid_lines("G1", "y");
    
    //===============================================================
    //
    // Send some initialization commands to Grace [G2]
    //
    //===============================================================
    GracePrintf("FOCUS G2");
    GracePrintf("LEGEND 0.2, 0.87");
    GracePrintf("LEGEND CHAR SIZE 1.0");
    GracePrintf("TITLE SIZE 1.");
    GracePrintf("SUBTITLE SIZE 0.75");
    
    //===============================================================
    // overall setup for G2
    //===============================================================
    std::ostringstream strs;
    strs << "world xmax " << scientific << xmax;
    string command=strs.str();
    GracePrintf(command.c_str());
    
    GracePrintf("world xmin 150");
    GracePrintf("world ymax  2.0e-6");
    GracePrintf("world ymin -2.0e-6");
    
    GracePrintf("view xmin 0.85");
    GracePrintf("view xmax 1.45");
    GracePrintf("view ymin 0.48");
    GracePrintf("view ymax 0.850000");
    
    //===============================================================
    // setting for axis and scaling
    //===============================================================
    GracePrintf("XAXES SCALE LOGARITHMIC");
    GracePrintf("YAXES SCALE NORMAL");
    //GracePrintf("YAXES SCALE LOGARITHMIC");
    
    GracePrintf("xaxis tick major 10");
    GracePrintf("xaxis tick minor 1");
    GracePrintf("yaxis tick major 2.0e-6");
    GracePrintf("yaxis tick minor 1.0e-6");
    
    GracePrintf("xaxis ticklabel format power");
    GracePrintf("xaxis ticklabel prec 0");
    set_grid_lines("G2", "x");
    
    GracePrintf("yaxis ticklabel format scientific");
    GracePrintf("yaxis ticklabel prec 1");
    GracePrintf("yaxis ticklabel place opposite");
    
    set_grid_lines("G2", "y");
    
    //===============================================================
    //
    // Send some initialization commands to Grace [G3]
    //
    //===============================================================
    GracePrintf("FOCUS G3");
    GracePrintf("LEGEND 0.2, 0.87");
    GracePrintf("LEGEND CHAR SIZE 1.0");
    GracePrintf("TITLE SIZE 1.2");
    GracePrintf("SUBTITLE SIZE 0.95");
    
    set_axis_label_fonts("G3", "1.2", "1.0");
    set_axis_label("G3", "x", "\\1x = h\\xn\\0/\\1kT\\s\\xg");    // x = hnu/kTg
    
    //===============================================================
    // overall setup for G3
    //===============================================================
    std::ostringstream strs2;
    strs2 << "world xmax " << scientific << xmax;
    command=strs2.str();
    GracePrintf(command.c_str());

    GracePrintf("world xmin 150");
    GracePrintf("world ymax  2.0e-6");
    GracePrintf("world ymin -2.0e-6");
    
    GracePrintf("view xmin 0.85");
    GracePrintf("view xmax 1.45");
    GracePrintf("view ymin 0.150000");
    GracePrintf("view ymax 0.40");
    
    //===============================================================
    // setting for axis and scaling
    //===============================================================
    GracePrintf("XAXES SCALE LOGARITHMIC");
    GracePrintf("YAXES SCALE NORMAL");
    //GracePrintf("YAXES SCALE LOGARITHMIC");
    
    GracePrintf("xaxis tick major 10");
    GracePrintf("xaxis tick minor 1");
    GracePrintf("yaxis tick major 2.0e-6");
    GracePrintf("yaxis tick minor 1.0e-6");
    
    GracePrintf("xaxis ticklabel format power");
    GracePrintf("xaxis ticklabel prec 0");
    set_grid_lines("G3", "x");
    
    GracePrintf("yaxis ticklabel format scientific");
    GracePrintf("yaxis ticklabel prec 1");
    GracePrintf("yaxis ticklabel place opposite");
    set_grid_lines("G3", "y");

    return;
}

//==================================================================================================
// grace output
//==================================================================================================
void prepare_Grace(bool write_to_disk)
{
    if(GraceOpenVA((char *)"xmgrace", 2048, "-geometry", "2880x15000", "-nosafe", "-noask", NULL) == -1)
        throw_error("prepare_Grace", "can't run grace", -1);
	
    //GracePrintf("PAGE SIZE 800, 600");
    GracePrintf("PAGE SIZE 915, 688");
    
	//===============================================================
	// Set output device 
	//===============================================================
	if(write_to_disk)
    {   
        GracePrintf("HARDCOPY DEVICE \"JPEG\"");
        GracePrintf("DEVICE \"JPEG\" FONT ANTIALIASING on");
        GracePrintf("DEVICE \"JPEG\" DPI 400");
        GracePrintf("DEVICE \"JPEG\" OP \"quality:100\"");
    }
    
    GracePrintf("ARRANGE(2, 1, 0.12, 0.1, 0.08)");

	//===============================================================
    //
	// Send some initialization commands to Grace [G0]
    //
	//===============================================================
    GracePrintf("FOCUS G0");
    GracePrintf("LEGEND 0.2, 0.87");
    GracePrintf("LEGEND CHAR SIZE 1.0");
    GracePrintf("TITLE SIZE 1.2");
    GracePrintf("SUBTITLE SIZE 0.95");

    set_axis_label_fonts("G0", "1.2", "1.0");
    set_axis_label("G0", "x", "");                                // empty
    //set_axis_label("G0", "y", "\\1x\\S\\03\\N \\xD\\1n\\s\\1x"); // x^3 Dn
    set_axis_label("G0", "y", "\\xD\\1I\\s\\1x\\N\\4 [ Jy/sr ]"); // DI [ Jy/sr ]

    //===============================================================
    // overall setup for G0
    //===============================================================
	GracePrintf("world xmax 150.0");
	GracePrintf("world xmin 0.0001");
	GracePrintf("world ymax  2.0e-6");
	GracePrintf("world ymin -2.0e-6");
    
	GracePrintf("view xmin 0.18");
	GracePrintf("view xmax 1.28");
    GracePrintf("view ymin 0.52");
    GracePrintf("view ymax 0.89");

    if(print_sel=="mu")
    {
        GracePrintf("world xmax 150.0");
        GracePrintf("world xmin 0.5");
        set_axis_label("G0", "y", "\\xm\\1\\sx");  // mu_x
    }
    
    //===============================================================
    // setting for axis and scaling
    //===============================================================
	GracePrintf("XAXES SCALE LOGARITHMIC");
	GracePrintf("YAXES SCALE NORMAL");
	//GracePrintf("YAXES SCALE LOGARITHMIC");
	
	GracePrintf("xaxis tick major 10");
	GracePrintf("xaxis tick minor 1");
	GracePrintf("yaxis tick major 2.0e-6");
	GracePrintf("yaxis tick minor 1.0e-6");

    GracePrintf("xaxis ticklabel format power");
    GracePrintf("xaxis ticklabel prec 0");
    GracePrintf("xaxis ticklabel off");
    set_grid_lines("G0", "x");

    GracePrintf("yaxis ticklabel format scientific");
    GracePrintf("yaxis ticklabel prec 1");
    set_grid_lines("G0", "y");

	//===============================================================
    //
	// Send some initialization commands to Grace [G1]
    //
	//===============================================================
    GracePrintf("FOCUS G1");
    GracePrintf("LEGEND 0.2, 0.87");
    GracePrintf("LEGEND CHAR SIZE 1.0");
    GracePrintf("TITLE SIZE 1.2");
    GracePrintf("SUBTITLE SIZE 0.95");

    set_axis_label_fonts("G1", "1.2", "1.0");
    set_axis_label("G1", "x", "\\1x = h\\xn\\0/\\1kT\\s\\xg");    // x = hnu/kTg
    set_axis_label("G1", "y", "\\xD\\1T\\s\\xg\\N /\\1T\\s\\xg"); // DT/Tg

    //===============================================================
    // overall setup for G1
    //===============================================================
    GracePrintf("world xmax 150.0");
    GracePrintf("world xmin 0.0001");
    GracePrintf("world ymax  2.0e-6");
    GracePrintf("world ymin -2.0e-6");
    
	GracePrintf("view xmin 0.18");
	GracePrintf("view xmax 1.28");
    GracePrintf("view ymin 0.1");
    GracePrintf("view ymax 0.48");

    //===============================================================
    // setting for axis and scaling
    //===============================================================
    GracePrintf("XAXES SCALE LOGARITHMIC");
    GracePrintf("YAXES SCALE NORMAL");
    //GracePrintf("YAXES SCALE LOGARITHMIC");
    
    GracePrintf("xaxis tick major 10");
	GracePrintf("xaxis tick minor 1");
    GracePrintf("yaxis tick major 2.0e-6");
    GracePrintf("yaxis tick minor 1.0e-6");

    GracePrintf("xaxis ticklabel format power");
    GracePrintf("xaxis ticklabel prec 0");
    set_grid_lines("G1", "x");
    
    GracePrintf("yaxis ticklabel format scientific");
    GracePrintf("yaxis ticklabel prec 1");
    set_grid_lines("G1", "y");
    
	return;
}


//==================================================================================================
// output figure
//==================================================================================================
void output_Grace(double zout, bool write_to_disk,
                  const vector<double> &xarr, vector<double> &yarr,
                  const vector<double> &x2arr, vector<double> &y2arr, vector<double> &y2arr_S,
                  string exten, int output_count,
                  int Te_mode, string path)
{
    //==============================================================================================
    // preparations for G0
    //==============================================================================================
    GracePrintf("KILL G0.S0");
    GracePrintf("KILL G0.S1");
    GracePrintf("KILL G0.S2");
    GracePrintf("KILL G0.S3");
    //
    GracePrintf("G0.s0 LINEWIDTH 1.5");
    GracePrintf("G0.s0 LINESTYLE 1");
    GracePrintf("G0.s0 on");
    //
    GracePrintf("G0.s1 COLOR 2");
    GracePrintf("G0.s1 LINESTYLE 3");
    GracePrintf("G0.s1 LINEWIDTH 1");
    GracePrintf("G0.s1 on");
    //
    GracePrintf("G0.s2 COLOR 4");
    GracePrintf("G0.s2 LINESTYLE 3");
    GracePrintf("G0.s2 LINEWIDTH 2");
    GracePrintf("G0.s2 on");
    //
    GracePrintf("G0.s3 COLOR 4");
    GracePrintf("G0.s3 LINESTYLE 4");
    GracePrintf("G0.s3 LINEWIDTH 1");
    GracePrintf("G0.s3 on");
    //
    if(print_sel=="DIx")
    {
        GracePrintf("G0.s0 LEGEND \"\\4Total Signal\"");
        GracePrintf("G0.s1 LEGEND \"\\4Temperature removed\"");
        
        if(Get_initial_def_PDE().include_Atomic_Source_term)
        {
            GracePrintf("G0.s2 LEGEND \"\\4Atomic emission (rescaled)\"");
            GracePrintf("G0.s3 LEGEND \"\\4Atomic emission (rescaled, simple)\"");
        }
    }
    
    //==============================================================================================
    // preparations for G1
    //==============================================================================================
    GracePrintf("KILL G1.S0");
    GracePrintf("KILL G1.S1");
    GracePrintf("KILL G1.S2");
    GracePrintf("KILL G1.S3");
    //
    GracePrintf("G1.s0 LINEWIDTH 1.5");
    GracePrintf("G1.s0 on");
    //
    GracePrintf("G1.s1 COLOR 2");
    GracePrintf("G1.s1 LINESTYLE 3");
    GracePrintf("G1.s1 LINEWIDTH 1");
    GracePrintf("G1.s1 on");
    //
    GracePrintf("G1.s2 COLOR 2");
    GracePrintf("G1.s2 LINESTYLE 3");
    GracePrintf("G1.s2 on");
    
    //==============================================================================================
     const inputs_def_PDE inputs=Get_inputs_def_PDE();
    
    //==============================================================================================
    // effective temperature shift with respect to photon number
    //==============================================================================================
    double DelTeffN=define_PDE::Get_DTg_eff_N()/define_PDE::Get_Tg();
    
    //==============================================================================================
    // find index with x~5 and compute G(x) [used as criterion to shift temperature]
    //==============================================================================================
    int index_x5=yarr.size()-2;
    //    do index_x5--;
    //    while(xarr[index_x5]>=1.0);
    double xref=xarr[index_x5];
    double munorm=compute_mu(xref,
                             yarr[index_x5]+temperature_shift(xref, DelTeffN),
                             define_PDE::Get_Tg()*(1.0+DelTeffN),
                             define_PDE::Get_Te());
    
    //==============================================================================================
    // find maximum of DI and then compare with DI_atomic
    //==============================================================================================
    double DI1max=1.0e-300, DI2max=1.0e-300, scale_DI2=1.0;
    for(int i=0; i<(int)xarr.size(); i++)
    {
        double x3=pow(xarr[i], 3);
        if(fabs(yarr[i] *x3)>DI1max) DI1max=fabs(yarr[i] *x3);
        if(xarr[i]>50.0) break;
    }
    for(int i=0; i<(int)x2arr.size(); i++)
    {
        double x3=pow(x2arr[i], 3);
        if(fabs(y2arr[i]*x3)>DI2max) DI2max=fabs(y2arr[i]*x3);
        if(xarr[i]>50.0) break;
    }
    scale_DI2=(DI2max>=1.0e-30 ? DI1max/DI2max : 1.0);
    if(scale_DI2!=1.0) cout << " factor = " << scale_DI2 << endl;
    
    //==============================================================================================
    // approximations for mu following C13 (arXiv:1312.6030)
    //==============================================================================================
    //double xc=8.599e-3*sqrt(zout/2.0e+6);
    double xc=compute_xc(define_PDE::Get_Tg(),
                         define_PDE::Get_Np(),
                         define_PDE::Get_NHeII(),
                         define_PDE::Get_NHeIII());
    
    double normfac0=exp(-xc/xref);
    
    double dlogmudy_a=-0.7769*xc;
    //    double dlogmudy_a=-(0.7769-0.1007)*xc;
    double Aa=1.0-(1.091-log(xc))*dlogmudy_a;
    double normfaca=Aa*exp(-xc/xref)+dlogmudy_a*log(xref/xc)*exp(-xc/xref);
    
    //double dlogmudy_b=1.1106/2.1419/4.0*dlogmudy_a;
    //double Ab=1.0-(1.091-log(xc))*dlogmudy_b;
    //double normfacb=Ab*exp(-xc/xref)+dlogmudy_b*log(xref/xc)*exp(-xc/xref);
    
    //double dlogmudy_b=-0.7769*xc;
    //double Ab=-2.19229*(1.0-0.8364256*xc*log(xc))/xc*dlogmudy_b;
    //double normfacb=Ab*exp(-xc/xref)+dlogmudy_b*log(xref/xc)*exp(-xc/xref);
    
    double dlogmudy_b=-0.7769*xc/1.7;
    double Ab=1.0+0.336*pow(xc, 0.598);
    double normfacb=Ab*exp(-xc/xref)+dlogmudy_b*log(xref/xc)*exp(-xc/xref)+D_mu_func(xref, xc)*dlogmudy_b;
    
    //==============================================================================================
    // main output
    //==============================================================================================
    int mem=calc_spline_coeffies_JC((int)xarr.size(), &xarr[0], &yarr[0], "spec");
    //int mem2=(x2arr.size()>10 ? calc_spline_coeffies_JC((int)x2arr.size(), &x2arr[0], &y2arr[0], "spec 2") : -10);

    //==============================================================================================
    // Dn part
    //==============================================================================================
    for (int i = 0; i < (int)xarr.size(); i++)
    {
        double xxx=xarr[i];

        //==========================================================================================
        if(print_sel=="mu")
        {
            double mucorr=compute_mu(xxx,
                                     yarr[i]+temperature_shift(xxx, DelTeffN),
                                     define_PDE::Get_Tg()*(1.0+DelTeffN),
                                     define_PDE::Get_Te());
            
            double muappr0=munorm*exp(-xc/xxx)/normfac0;
            //
            double muappr1a=munorm*exp(-xc/xxx)/normfaca;
            muappr1a*=Aa+dlogmudy_a*log(xxx/xc);
            //
            double muappr1b=munorm*exp(-xc/xxx)/normfacb;
            muappr1b*=Ab+dlogmudy_b*log(xxx/xc);
            muappr1b+=D_mu_func(xxx, xc)*dlogmudy_b*munorm/normfacb;
            
            //double mu=log(1.0/(n_pl+yarr[i])+1.0)-xxx;
            //GracePrintf("G0.s0 point %10.40f, %10.40f", xxx, mu);
            
            GracePrintf("G0.s0 point %10.40f, %10.40f", xxx, mucorr);
            GracePrintf("G0.s1 point %10.40f, %10.40f", xxx, muappr0);
            GracePrintf("G0.s2 point %10.40f, %10.40f", xxx, muappr1a);
            GracePrintf("G0.s3 point %10.40f, %10.40f", xxx, muappr1b);
        }
        
        //==========================================================================================
        if(print_sel=="DIx")
        {
            double Dnu=yarr[i]*pow(xxx, 3)*270.0e+6;
            
            if(Te_mode==9)
            {
                //JC: This still does not make 100% sense... please Check again!
                
                double DTref_Tgin=define_PDE::Get_DT_Tg_shift_tot();
                double xs=xxx, x=xs/(1.0+DTref_Tgin);
                
                // interpolate spectrum Dn(x) --> Dn(x*)
                if(x<xarr[0]) yarr[i]=yarr[0];
                else if(x>xarr[xarr.size()-1]) Dnu=yarr[xarr.size()-1];
                else Dnu=calc_spline_JC(x, mem);
                Dnu*=pow(xxx, 3); // 270e+6 is conversion to Jy/sr
                
                // the solver treats the temperature part separately. Thus, shift back.
                Dnu+=temperature_shift(xs, -DTref_Tgin/(1.0+DTref_Tgin))*pow(xxx, 3);
                
                Dnu*=270.0e+6; // 270e+6 is conversion to Jy/sr
            }
            
            //======================================================================================
            // shift by number conservation if requested [JC mod Oct 13th, 2013]
            //======================================================================================
            double Dnueff=(remove_DT ? temperature_shift(xxx, DelTeffN)*pow(xxx, 3) : 0.0)*270.0e+6;
            
            GracePrintf("G0.s0 point %10.40f, %10.40f", xxx, Dnu);
            if(remove_DT) GracePrintf("G0.s1 point %10.40f, %10.40f", xxx, Dnu+Dnueff);
        }

        //==========================================================================================
        // other outputs if wanted...
        //==========================================================================================
        //vector<double> K=define_PDE::Get_Kx();
        //GracePrintf("G0.s0 point %10.40f, %10.40f", xxx, K[i]);
        
        // double exp_x=exp(-xxx), n_pl=exp_x/(1.0-exp_x);
        // double DI_em=xxx*K[i]*( 1.0 - (n_pl+yarr[i])*(pow(exp_x, -Tg/Te)-1.0) );
        //GracePrintf("G0.s0 point %10.40f, %10.40f", xxx, DI_em*1.0e+20);
        
        //double xe=xxx, exp_xe=exp(-xe), n_ple=exp_xe/(1.0-exp_xe);
        //yt=pow(xe, 3)*Dye*n_ple*xe/(1.0-exp_xe)*(xe*(1.0+exp_xe)/(1.0-exp_xe)-4.0);
        //yt=yarr[i]/n_pl;
        //GracePrintf("g0.s1 point %10.40f, %10.40f", xxx, yt);
        
        //yt=pow(xe, 3)*superposition_of_bb(xxx, 1.0, Dye);
        //GracePrintf("g0.s2 point %10.40f, %10.40f", xxx, yt);
    }

    //==============================================================================================
    // distortion become of atomic transitions
    //==============================================================================================
    if(print_sel=="DIx")
        for (int i = 0; i < (int)x2arr.size(); i++)
        {
            double xxx=x2arr[i];
            double DI_atom=scale_DI2 * y2arr[i]*pow(xxx, 3)*270.0e+6;
            GracePrintf("G0.s2 point %10.40f, %10.40f", xxx, DI_atom);
            DI_atom=scale_DI2 * y2arr_S[i]*pow(xxx, 3)*270.0e+6;
            GracePrintf("G0.s3 point %10.40f, %10.40f", xxx, DI_atom);
        }

    GracePrintf("FOCUS G0");
    GracePrintf("AUTOSCALE YAXES");

    //==============================================================================================
    // temperature part I
    //==============================================================================================
    for (int i = 0; i < (int)xarr.size(); i++)
    {
        double xxx=xarr[i];
        if(xxx>10.0) break;
        
        double DTg_Tg=compute_Tg_x(xxx, yarr[i], define_PDE::Get_Tg_fac())-1.0;
        //------------------------------------------------------------------------------------------
        // JC mod Oct 14th, 2013: slightly different though!
        //------------------------------------------------------------------------------------------
        //double DTg_Tg=compute_DTg_x(xxx, yarr[i], define_PDE::Get_Tg_fac());
        //------------------------------------------------------------------------------------------
        GracePrintf("G1.s0 point %10.40f, %10.40f", xxx, DTg_Tg);
    }

    GracePrintf("FOCUS G1");
    GracePrintf("AUTOSCALE YAXES");
    
    //==============================================================================================
    // temperature part II (after rescaling...)
    //==============================================================================================
    for (int i = 0; i < (int)xarr.size(); i++)
    {
        double xxx=xarr[i];
        if(xxx<=10.0) continue;
        
        double DTg_Tg=compute_Tg_x(xxx, yarr[i], define_PDE::Get_Tg_fac())-1.0;
        //------------------------------------------------------------------------------------------
        // JC mod Oct 14th, 2013: slightly different though!
        //------------------------------------------------------------------------------------------
        //double DTg_Tg=compute_DTg_x(xxx, yarr[i], define_PDE::Get_Tg_fac());
        //------------------------------------------------------------------------------------------
        if(xxx<=150.0) GracePrintf("G1.s0 point %10.40f, %10.40f", xxx, DTg_Tg);
    }
    
    // add vertical lines where Ly-c is
    if(Get_initial_def_PDE().include_Atomic_Source_term)
    {
        add_vertical_line("g1.s1", 13.6*const_e/const_kB/define_PDE::Get_Tz());
        if(initial_def_PDE_vars().include_HeII)
            add_vertical_line("g1.s1", 4*13.6*const_e/const_kB/define_PDE::Get_Tz());
    }
    else GracePrintf("AUTOSCALE YAXES");
    
    //======================================================================================
    // write output to disc if needed
    //======================================================================================
    string command, dumstr;
    
    if(write_to_disk)
    {
        string namef=path+"./temp/JPEG/sol"+exten+"."+int_to_string(output_count, 5)+".jpg";
        command="PRINT TO \""+namef+"\"";
        GracePrintf(command.c_str());
    }
    
    //==============================================================================================
    // Title with redshift info (just for Graph 0)
    //==============================================================================================
    GracePrintf("FOCUS G0");
    
    std::ostringstream strT, strTb;
    strT.precision(3);
    strTb.precision(3);
    
    if(Te_mode==0) command="TITLE \"\\4No energy injection\"";
    
    else if(Te_mode==1)
    {
        command="TITLE \"\\4Annihilating particle";
        strT << inputs.initial.f_ann;
        dumstr= strT.str();
        command+=" ( \\1f\\0\\sann\\N = " + dumstr + " )\"";
    }
    else if(Te_mode==2)
    {
        command="TITLE \"\\4Decaying particle";
        strT << 1.0/inputs.derived.Gamma_X;
        strTb << inputs.initial.f_X;
        dumstr= strT.str();
        command+=" ( \\1t\\0\\sX\\N = " + dumstr + " and ";
        dumstr= strTb.str();
        command+="\\1f\\0\\sX\\N = " + dumstr + " )\"";
    }
    else if(Te_mode==3)
    {
        command="TITLE \"\\4Quasi-instantaneous energy release";
        strT << inputs.initial.f_h;
        strTb << inputs.initial.z_h;
        dumstr= strT.str();
        command+=" ( \\1f\\0\\s\\xd\\0\\N = " + dumstr + " and ";
        dumstr= strTb.str();
        command+="\\1z\\0\\sh\\N = " + dumstr + " )\"";
    }
    else if(Te_mode==4)
    {
        //command="TITLE \"\\4Dissipation of acoustic modes (Hu1994)";
        command="TITLE \"\\4Dissipation of acoustic modes (approx CKS2012)";
        strT << inputs.initial.nS;
        strTb << inputs.initial.nrun;
        dumstr= strT.str();
        command+=" ( \\1n\\0\\sS\\0\\N = " + dumstr + " and ";
        dumstr= strTb.str();
        command+="\\1n\\0\\srun\\N = " + dumstr + " )\"";
    }
    else if(Te_mode==5)
    {
        command="TITLE \"\\4Specified heating rate for electrons\"";
    }
    else if(Te_mode==6)
    {
        command="TITLE \"\\4Dissipation of acoustic modes (CKS2012)";
        strT << inputs.initial.nS;
        strTb << inputs.initial.nrun;
        dumstr= strT.str();
        command+=" ( \\1n\\0\\sS\\0\\N = " + dumstr + " and ";
        dumstr= strTb.str();
        command+="\\1n\\0\\srun\\N = " + dumstr + " )\"";
    }
    else if(Te_mode==9)
    {
        command="TITLE \"\\4Photon injection problem";
        strT << inputs.initial.xinj;
        strTb << inputs.initial.DN_N_inj;
        dumstr= strT.str();
        command+=" ( \\1x\\0\\s0\\0\\N = " + dumstr + " and ";
        dumstr= strTb.str();
        command+="\\xD\\1N\\0/\\1N\\0\\N = " + dumstr + " )\"";
    }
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
    strs << scientific << define_PDE::Get_Drhoe(); // == Te/Tg-1
    dumstr=strs.str();
    command+="\\xD\\1T\\s\\0e\\N / \\1T\\s\\xg\\N\\0 = "+dumstr+"   ||   ";
    
    strs.str("");
    strs << scientific << define_PDE::Get_Tg_eff_rho()/define_PDE::Get_Tz()-1.0;
    dumstr=strs.str();
    command+="\\xD\\1T\\s\\0eff\\N / \\1T\\s\\1z\\N\\0 = "+dumstr+"   ||   ";
    
    strs.str("");
    strs << scientific << define_PDE::Get_ye();
    dumstr=strs.str();
    command+="\\1y\\s\\0e\\N = "+dumstr+"\"";
    //==============================================================================================
    
    GracePrintf(command.c_str());

    if(write_to_disk) GracePrintf("PRINT");
    GracePrintf("redraw");
    
    free_spline_JC(mem);
    
    //wait_f_r();
    
    return;
}

//==================================================================================================
//==================================================================================================
