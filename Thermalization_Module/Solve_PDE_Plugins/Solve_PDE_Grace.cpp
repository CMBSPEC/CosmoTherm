//==================================================================================================
// support for grace
//==================================================================================================
#include <grace_np.h>

//string print_sel="mu";
string print_sel="DIx";

bool remove_DT=0;
bool auto_scale_full=0;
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

//==================================================================================================
void set_axis_label(string focused_graph, string axis, string label)
{
    GracePrintf(("FOCUS "+focused_graph).c_str());
    string command="";
    if(axis=="x") command ="XAXIS LABEL \""+label+"\"";
    if(axis=="y") command ="YAXIS LABEL \""+label+"\"";
    GracePrintf(command.c_str());
    
    return;
}

//==================================================================================================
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

//==================================================================================================
void add_vertical_line(string set, double x, double ymin=-1.0e+10, double ymax=1.0e+10)
{
    GracePrintf((set+" point %10.16f, %10.16f").c_str(), x*(1.0-1.0e-10),  ymin);
    GracePrintf((set+" point %10.16f, %10.16f").c_str(), x*(1.0        ),  ymax);
    GracePrintf((set+" point %10.16f, %10.16f").c_str(), x*(1.0+1.0e-10),  ymin);
    
    return;
}

void add_vertical_lines_H_He(string set, bool include_HeII,
                             double yl=-1.0e+10, double yu=1.0e+10)
{
    double Tz=define_PDE::Get_Tz();
    add_vertical_line(set, 13.6*const_e/const_kB/Tz, yl, yu);
    add_vertical_line(set, 26.6*const_e/const_kB/Tz, yl, yu);
    //if(include_HeII) add_vertical_line(set, 4*13.6*const_e/const_kB/Tz, yl, yu);
    add_vertical_line(set, 4*13.6*const_e/const_kB/Tz, yl, yu);

    return;
}

//==================================================================================================
double find_maximum_DI(double xbreak, const vector<double> &xarr, const vector<double> &yarr)
{
    double DImax=1.0e-300;
    
    for(int i=0; i<(int)xarr.size(); i++)
    {
        double x3=pow(xarr[i], 3);
        if(fabs(yarr[i] *x3)>DImax) DImax=fabs(yarr[i] *x3);
        if(xarr[i]>xbreak) break;
    }
    
    return DImax;
}
    
//==================================================================================================
template <class T>
string convert_Grace_command(string start, T val)
{
    std::ostringstream strs;
    strs << start << val;
    return strs.str();
}

//==================================================================================================
void prepare_Title_and_Subtitle(string focused_graph)
{
    GracePrintf(("FOCUS "+focused_graph).c_str());
    
    GracePrintf("LEGEND 0.2, 0.87");
    GracePrintf("LEGEND CHAR SIZE 1.0");
    GracePrintf("TITLE SIZE 1.2");
    GracePrintf("SUBTITLE SIZE 0.95");

    return;
}

//==================================================================================================
void kill_all_data(string focused_graph, int Smax)
{
    for(int k=0; k<=Smax; k++)
        GracePrintf(convert_Grace_command("KILL "+focused_graph+".S", k).c_str());
    
    return;
}

//==================================================================================================
void set_view(string focused_graph, double xvmin, double xvmax, double yvmin, double yvmax)
{
    GracePrintf(("FOCUS "+focused_graph).c_str());

    string command=convert_Grace_command("view xmin ", xvmin);
    GracePrintf(command.c_str());

    command=convert_Grace_command("view xmax ", xvmax);
    GracePrintf(command.c_str());

    command=convert_Grace_command("view ymin ", yvmin);
    GracePrintf(command.c_str());

    command=convert_Grace_command("view ymax ", yvmax);
    GracePrintf(command.c_str());

    return;
}

//==================================================================================================
void set_world(string focused_graph, double xmin, double xmax, double ymin, double ymax)
{
    GracePrintf(("FOCUS "+focused_graph).c_str());

    GracePrintf("XAXES SCALE NORMAL");
    GracePrintf("YAXES SCALE NORMAL");

    string command=convert_Grace_command("world xmin ", xmin);
    GracePrintf(command.c_str());
    
    command=convert_Grace_command("world xmax ", xmax);
    GracePrintf(command.c_str());
    
    command=convert_Grace_command("world ymin ", ymin);
    GracePrintf(command.c_str());
    
    command=convert_Grace_command("world ymax ", ymax);
    GracePrintf(command.c_str());
}

//==================================================================================================
void setup_axis_ticks_LOG_LIN(string focused_graph, bool xon, bool yon)
{
    GracePrintf(("FOCUS "+focused_graph).c_str());
    
    GracePrintf("XAXES SCALE LOGARITHMIC");
    GracePrintf("YAXES SCALE NORMAL");
    
    GracePrintf("xaxis tick major 10");
    GracePrintf("xaxis tick minor 1");
    GracePrintf("yaxis tick major 1.0e-6");
    GracePrintf("yaxis tick minor 5.0e-7");
    
    GracePrintf("xaxis ticklabel off");
    if(xon) GracePrintf("xaxis ticklabel on");
    GracePrintf("xaxis ticklabel format power");
    GracePrintf("xaxis ticklabel prec 0");
    set_grid_lines(focused_graph, "x");
    
    GracePrintf("yaxis ticklabel off");
    if(yon) GracePrintf("yaxis ticklabel on");
    GracePrintf("yaxis ticklabel format scientific");
    GracePrintf("yaxis ticklabel prec 1");
    set_grid_lines(focused_graph, "y");
    
    return;
}
    
void setup_axis_ticks_LOG_LOG(string focused_graph, bool xon, bool yon)
{
    GracePrintf(("FOCUS "+focused_graph).c_str());
    
    GracePrintf("XAXES SCALE LOGARITHMIC");
    GracePrintf("YAXES SCALE LOGARITHMIC");
    
    GracePrintf("xaxis tick major 10");
    GracePrintf("xaxis tick minor 1");
    GracePrintf("yaxis tick major 1000");
    GracePrintf("yaxis tick minor 100");
    
    GracePrintf("xaxis ticklabel off");
    if(xon) GracePrintf("xaxis ticklabel on");
    GracePrintf("xaxis ticklabel format power");
    GracePrintf("xaxis ticklabel prec 0");
    set_grid_lines(focused_graph, "x");
    
    GracePrintf("yaxis ticklabel off");
    if(yon) GracePrintf("yaxis ticklabel on");
    GracePrintf("xaxis ticklabel format power");
    GracePrintf("xaxis ticklabel prec 0");
    set_grid_lines(focused_graph, "y");
    
    return;
}

//==================================================================================================
void set_linestyle(string focused_graphset, int color, double width, int style)
{
    string command=convert_Grace_command(focused_graphset+" COLOR ", color);
    GracePrintf(command.c_str());
    command=convert_Grace_command(focused_graphset+" LINEWIDTH ", width);
    GracePrintf(command.c_str());
    command=convert_Grace_command(focused_graphset+" LINESTYLE ", style);
    GracePrintf(command.c_str());
    GracePrintf((focused_graphset+" on").c_str());
    
    return;
}

//==================================================================================================
// grace output for high frequency injection case
//==================================================================================================
void prepare_Grace_high_frequency(double xmax)
{
    GracePrintf("ARRANGE(2, 2, 0.12, 0.1, 0.08)");
    double xsplit=30.0;
    
    //===============================================================
    //
    // Send some initialization commands to Grace [G0]
    //
    //===============================================================
    prepare_Title_and_Subtitle("G0");

    set_axis_label_fonts("G0", "1.2", "1.0");
    set_axis_label("G0", "x", "");                                // empty
    set_axis_label("G0", "y", "\\xD\\1I\\s\\1x\\N\\4 [ Jy/sr ]"); // DI [ Jy/sr ]

    set_world("G0", 0.0001, xsplit, -2.0e-6, 2.0e-6);
    set_view ("G0", 0.20, 0.807, 0.48, 0.85);
    setup_axis_ticks_LOG_LIN("G0", 1, 1);
    
    //===============================================================
    //
    // Send some initialization commands to Grace [G1]
    //
    //===============================================================
    prepare_Title_and_Subtitle("G1");

    set_axis_label_fonts("G1", "1.2", "1.0");
    set_axis_label("G1", "x", "\\1x = h\\xn\\0/\\1kT\\s\\xg");    // x = hnu/kTg
    set_axis_label("G1", "y", "\\xD\\1T\\s\\xg\\N /\\1T\\s\\xg"); // DT/Tg
    
    set_world("G1", 0.0001, xsplit, -2.0e-6, 2.0e-6);
    set_view ("G1", 0.20, 0.807, 0.10, 0.42);
    setup_axis_ticks_LOG_LIN("G1", 1, 1);

    //===============================================================
    //
    // Send some initialization commands to Grace [G2]
    //
    //===============================================================
    prepare_Title_and_Subtitle("G2");

    set_world("G2", xsplit, xmax, -2.0e-6, 2.0e-6);
    set_view ("G2", 0.817, 1.45, 0.48, 0.85);
    setup_axis_ticks_LOG_LIN("G2", 1, 1);
    //set_world("G2", xsplit, xmax, 1.0e-30, 1.0e+4);
    //setup_axis_ticks_LOG_LOG("G2", 1, 1);
    GracePrintf("yaxis ticklabel place opposite");
    
    //===============================================================
    //
    // Send some initialization commands to Grace [G3]
    //
    //===============================================================
    prepare_Title_and_Subtitle("G3");

    set_axis_label_fonts("G3", "1.2", "1.0");
    set_axis_label("G3", "x", "\\1x = h\\xn\\0/\\1kT\\s\\xg");    // x = hnu/kTg
    
    set_world("G3", xsplit, xmax, -2.0e-6, 2.0e-6);
    set_view ("G3", 0.817, 1.45, 0.10, 0.42);
    setup_axis_ticks_LOG_LIN("G3", 1, 1);
    GracePrintf("yaxis ticklabel place opposite");

    return;
}

//==================================================================================================
// grace output
//==================================================================================================
void prepare_Grace_normal_runs(double xmax)
{
    GracePrintf("ARRANGE(2, 1, 0.12, 0.1, 0.08)");

	//===============================================================
    //
	// Send some initialization commands to Grace [G0]
    //
	//===============================================================
    GracePrintf("FOCUS G0");
    prepare_Title_and_Subtitle("G0");

    set_axis_label_fonts("G0", "1.2", "1.0");
    set_axis_label("G0", "x", "");                                // empty
    set_axis_label("G0", "y", "\\xD\\1I\\s\\1x\\N\\4 [ Jy/sr ]"); // DI [ Jy/sr ]

    //===============================================================
    // overall setup for G0
    //===============================================================
    set_world("G0", 0.0001, 150, -2.0e-6, 2.0e-6);
    set_view ("G0", 0.18, 1.28, 0.52, 0.89);

    if(print_sel=="mu")
    {
        GracePrintf("world xmax 150.0");
        GracePrintf("world xmin 0.5");
        set_axis_label("G0", "y", "\\xm\\1\\sx");  // mu_x
    }
    
    //===============================================================
    // setting for axis and scaling
    //===============================================================
    setup_axis_ticks_LOG_LIN("G0", 0, 1);

	//===============================================================
    //
	// Send some initialization commands to Grace [G1]
    //
	//===============================================================
    GracePrintf("FOCUS G1");
    prepare_Title_and_Subtitle("G1");

    set_axis_label_fonts("G1", "1.2", "1.0");
    set_axis_label("G1", "x", "\\1x = h\\xn\\0/\\1kT\\s\\xg");    // x = hnu/kTg
    set_axis_label("G1", "y", "\\xD\\1T\\s\\xg\\N /\\1T\\s\\xg"); // DT/Tg

    //===============================================================
    // overall setup for G1
    //===============================================================
    set_world("G1", 0.0001, 150, -2.0e-6, 2.0e-6);
    set_view ("G1", 0.18, 1.28, 0.1, 0.48);

    //===============================================================
    // setting for axis and scaling
    //===============================================================
    setup_axis_ticks_LOG_LIN("G1", 1, 1);

	return;
}

//==================================================================================================
// grace output
//==================================================================================================
void prepare_Grace(bool write_to_disk, double xmax)
{
    string canv_size=(small_canvas ? "1100x780" : "2880x15000");
    
    if(GraceOpenVA((char *)"xmgrace", 2048, "-geometry", canv_size.c_str(), "-nosafe", "-noask", NULL) == -1)
        throw_error("prepare_Grace", "can't run grace", -1);
    
    if(small_canvas)
    {
        if(xmax>160.0 && Get_initial_def_PDE().include_photon_injection_decay)
            GracePrintf("PAGE RESIZE 820, 512");
        else GracePrintf("PAGE RESIZE 690, 512");
    }
    else
    {
        if(xmax>160.0 && Get_initial_def_PDE().include_photon_injection_decay)
            GracePrintf("PAGE SIZE 1110, 692");
        else GracePrintf("PAGE SIZE 915, 688");
    }
    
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
    
    //===============================================================
    // select plot setup
    //===============================================================
    if(xmax>160.0 && Get_initial_def_PDE().include_photon_injection_decay)
        prepare_Grace_high_frequency(xmax);
    
    else prepare_Grace_normal_runs(xmax);
    
    return;
}

//==================================================================================================
void write_title_string(double positionx, double positiony, double size, int Te_mode)
{
    const inputs_def_PDE inputs=Get_inputs_def_PDE();
    
    GracePrintf("with STRING");
    GracePrintf("STRING ON");
    GracePrintf("STRING LOCTYPE VIEW");
    
    std::ostringstream strsize;
    strsize << size << endl;
    GracePrintf(("STRING CHAR SIZE "+strsize.str()).c_str());
    
    string command;
    std::ostringstream strT, strTb;
    strT.precision(3); strTb.precision(3);

    if(Te_mode==0 && !inputs.initial.include_Hubble) command="\\4No energy injection";
    else if(Te_mode==0 && inputs.initial.include_Hubble) command="\\4Hubble expansion";

    else if(Te_mode==1)
    {
        command="\\4Annihilating particle";
        strT << inputs.initial.f_ann;
        command+=" ( \\1f\\0\\sann\\N = " + strT.str() + " )";
    }
    else if(Te_mode==2)
    {
        command="\\4Decaying particle";
        strT << 1.0/inputs.derived.Gamma_X;
        strTb << inputs.initial.f_X;
        command+=" ( \\1t\\0\\sX\\N = " + strT.str() + " and ";
        command+="\\1f\\0\\sX\\N = " + strTb.str() + " )";
    }
    else if(Te_mode==3)
    {
        command="\\4Quasi-instantaneous energy release";
        strT << inputs.initial.f_h;
        strTb << inputs.initial.z_h;
        command+=" ( \\1f\\0\\s\\xd\\0\\N = " + strT.str() + " and ";
        command+="\\1z\\0\\sh\\N = " + strTb.str() + " )";
    }
    else if(Te_mode==4)
    {
        //command="\\4Dissipation of acoustic modes (Hu1994)";
        command="\\4Dissipation of acoustic modes (approx CKS2012)";
        strT << inputs.initial.nS;
        strTb << inputs.initial.nrun;
        command+=" ( \\1n\\0\\sS\\0\\N = " + strT.str() + " and ";
        command+="\\1n\\0\\srun\\N = " + strTb.str() + " )";
    }
    else if(Te_mode==5)
    {
        command="\\4Specified heating rate for electrons";
    }
    else if(Te_mode==6)
    {
        command="\\4Dissipation of acoustic modes (CKS2012)";
        strT << inputs.initial.nS;
        strTb << inputs.initial.nrun;
        command+=" ( \\1n\\0\\sS\\0\\N = " + strT.str() + " and ";
        command+="\\1n\\0\\srun\\N = " + strTb.str() + " )";
    }
    else if(Te_mode==9)
    {
        command="\\4Photon injection problem";
        strT << inputs.initial.xinj;
        strTb << inputs.initial.DN_N_inj;
        command+=" ( \\1x\\0\\s0\\0\\N = " + strT.str() + " and ";
        command+="\\xD\\1N\\0/\\1N\\0\\N = " + strTb.str() + " )";
    }
    
    if(Get_initial_def_PDE().include_photon_injection_decay)
    {
        //command+="\\4 + Continous Photon injection";
        command="\\4Continous Photon injection";
        strT << scientific << inputs.initial.x_dec;
        strTb << scientific << inputs.derived.finj;
        command+=" (\\1x\\0\\sinj\\N = " + strT.str() + " | ";
        command+="\\1f\\0\\sinj\\N = " + strTb.str() + " )";
    }
    int len0=18, len=command.size()+5;
    
    command = "STRING DEF  \"" + command + "\"";
    strT.str("");
    strT << positionx + (0.5-positionx)/2.0*len/len0 << ", " << positiony << endl;
    GracePrintf(("STRING "+strT.str()).c_str());

    GracePrintf(command.c_str());
    
    return;
}

//==================================================================================================
void write_redshift_info(string position, string size, double zout)
{
    GracePrintf("with STRING");
    GracePrintf("STRING ON");
    GracePrintf("STRING LOCTYPE VIEW");
    GracePrintf(("STRING "+position).c_str());
    GracePrintf(("STRING CHAR SIZE "+size).c_str());
    
    string command, dumstr;
    std::ostringstream strs;
    strs.precision(3);

    //==============================================================================================
    // show redshift and other info as subtitle
    //==============================================================================================
    strs.str("");
    strs << scientific << zout;
    dumstr= strs.str();
    command="STRING DEF \"\\1z\\0 = "+dumstr+"   ||   ";
    
    strs.str("");
    strs << scientific << define_PDE::Get_Drhoe(); // == Te/Tg-1
    dumstr=strs.str();
    command+="\\xD\\1T\\s\\0e\\N / \\1T\\s\\xg\\N\\0 = "+dumstr+"   ||   ";
    
    strs.str("");
    strs << scientific << define_PDE::Get_Tg_eff_rho()/define_PDE::Get_Tz()-1.0;
    dumstr=strs.str();
    command+="\\xD\\1T\\s\\0eff\\N / \\1T\\s\\1z\\N\\0 = "+dumstr+"   ||   ";
    
    strs.str("");
    strs.precision(5);
    strs << scientific << define_PDE::Get_ye();
    dumstr=strs.str();
    command+="\\1y\\s\\0e\\N = "+dumstr+"\"";
    //==============================================================================================
    
    GracePrintf(command.c_str());
    
    return;
}

//==================================================================================================
// output figure when high frequency calculations are required
//==================================================================================================
void output_Grace_high_frequency_case(double zout,
                                      bool write_to_disk,
                                      const vector<double> &xarr, vector<double> &yarr, vector<double> &yarrII,
                                      const vector<double> &x2arr, vector<double> &y2arr, vector<double> &y2arr_S,
                                      string exten, int output_count, int Te_mode, string path)
{
    //==============================================================================================
    GracePrintf("FOCUS G0");
    string command="TITLE \"\\4Low Frequency\"";
    GracePrintf(command.c_str());
    
    GracePrintf("FOCUS G2");
    command="TITLE \"\\4High Frequency\"";
    GracePrintf(command.c_str());
    
    GracePrintf("CLEAR STRING");
    write_title_string(0.66, 0.96, 1.3, Te_mode);
    write_redshift_info("0.35, 0.875", "0.97", zout);

    //==============================================================================================
    // preparations for G0
    //==============================================================================================
    kill_all_data("G0", 7);
    set_linestyle("G0.s0", 1, 1.5, 1);
    set_linestyle("G0.s1", 2, 1.0, 3);
    set_linestyle("G0.s2", 4, 2.0, 3);
    set_linestyle("G0.s3", 4, 1.0, 4);
    set_linestyle("G0.s4", 2, 2.0, 1);
    set_linestyle("G0.s5", 2, 1.0, 3);
    set_linestyle("G0.s6", 4, 1.5, 3);
    set_linestyle("G0.s7", 2, 1.5, 3);

    //==============================================================================================
    // preparations for G2
    //==============================================================================================
    kill_all_data("G2", 7);
    set_linestyle("G2.s0", 1, 1.5, 1);
    set_linestyle("G2.s1", 2, 1.0, 3);
    set_linestyle("G2.s2", 4, 2.0, 3);
    set_linestyle("G2.s3", 4, 1.0, 4);
    set_linestyle("G2.s4", 2, 2.0, 1);
    set_linestyle("G2.s5", 2, 1.0, 3);
    set_linestyle("G2.s6", 4, 1.5, 3);
    set_linestyle("G2.s7", 2, 1.5, 3);

    //==============================================================================================
    // preparations for G1
    //==============================================================================================
    kill_all_data("G1", 7);
    set_linestyle("G1.s0", 1, 1.5, 1);
    set_linestyle("G1.s1", 2, 1.0, 3);
    set_linestyle("G1.s2", 2, 1.0, 3);
    set_linestyle("G1.s5", 2, 1.0, 3);
    set_linestyle("G1.s6", 4, 1.5, 3);
    set_linestyle("G1.s7", 2, 1.5, 3);

    //==============================================================================================
    // preparations for G3
    //==============================================================================================
    kill_all_data("G3", 7);
    set_linestyle("G3.s0", 1, 1.5, 1);
    set_linestyle("G3.s1", 2, 1.0, 3);
    set_linestyle("G3.s2", 2, 1.0, 3);
    set_linestyle("G3.s5", 2, 1.0, 3);
    set_linestyle("G3.s6", 4, 1.5, 3);
    set_linestyle("G3.s7", 2, 1.5, 3);

    //==============================================================================================
    // effective temperature shift with respect to photon number
    //==============================================================================================
    double DelTeffN=define_PDE::Get_DTg_eff_N()/define_PDE::Get_Tg();
    
    //==============================================================================================
    // find maximum of DI and then compare with DI_atomic
    //==============================================================================================
    double DI1max=find_maximum_DI(50.0, xarr, yarr);
    double DI2max=find_maximum_DI(50.0, x2arr, y2arr);
    double scale_DI2=(DI2max>=1.0e-30 ? DI1max/DI2max : 1.0);
    if(scale_DI2!=1.0) cout << " factor = " << scale_DI2 << endl;
    
    //==============================================================================================
    // main output
    //==============================================================================================
    int mem=calc_spline_coeffies_JC((int)xarr.size(), &xarr[0], &yarr[0], "spec");
    //int mem2=(x2arr.size()>10 ? calc_spline_coeffies_JC((int)x2arr.size(), &x2arr[0], &y2arr[0], "spec 2") : -10);
    
    //==============================================================================================
    // Dn part
    //==============================================================================================
    double G0_y_max=-1.0e+10, G0_y_min=1.0e+10;
    double G1_y_max=-1.0e+10, G1_y_min=1.0e+10;
    double G2_y_max=-1.0e+10, G2_y_min=1.0e+10;
    double G3_y_max=-1.0e+10, G3_y_min=1.0e+10;

    bool show_yII=(yarrII.size()==yarr.size() ? 1 : 0);

    for (int i = 0; i < (int)xarr.size(); i++)
    {
        double xxx=xarr[i];
        double Dnx=yarr[i]*pow(xxx, 3)*270.0e+6;
        double DnxII=(show_yII ? yarrII[i] : 0.0)*pow(xxx, 3)*270.0e+6;

        //======================================================================================
        // shift by number conservation if requested [JC mod Oct 13th, 2013]
        //======================================================================================
        double Dnxeff=(remove_DT ? temperature_shift(xxx, DelTeffN)*pow(xxx, 3) : 0.0)*270.0e+6;
        if(Dnx != Dnx) Dnx = 0.;
        if(Dnxeff != Dnxeff) Dnxeff = 0.;
        
        GracePrintf("G0.s0 point %10.40f, %10.40f", xxx, Dnx);
        if(remove_DT) GracePrintf("G0.s1 point %10.40f, %10.40f", xxx, Dnx+Dnxeff);
        if(show_yII) GracePrintf("G0.s7 point %10.40f, %10.40f", xxx, DnxII);

        GracePrintf("G2.s0 point %10.40f, %10.40f", xxx, Dnx);
        if(remove_DT) GracePrintf("G2.s1 point %10.40f, %10.40f", xxx, Dnx+Dnxeff);
        if(show_yII) GracePrintf("G2.s7 point %10.40f, %10.40f", xxx, DnxII);

        //======================================================================================
        // check what is maximum and minimum
        //======================================================================================
        G0_y_max=max(G0_y_max, Dnx); G0_y_min=min(G0_y_min, Dnx);
        if(xxx>150.){ G2_y_max=max(G2_y_max, Dnx); G2_y_min=min(G2_y_min, Dnx); }
    }
    
    //==============================================================================================
    // distortion from atomic transitions
    //==============================================================================================
    if(print_sel=="DIx")
        for (int i = 0; i < (int)x2arr.size(); i++)
        {
            double xxx=x2arr[i];
            double DI_atom=scale_DI2 * y2arr[i]*pow(xxx, 3)*270.0e+6;
            if(DI_atom != DI_atom) DI_atom = 0.;
            GracePrintf("G0.s2 point %10.40f, %10.40f", xxx, DI_atom);
            DI_atom=scale_DI2 * y2arr_S[i]*pow(xxx, 3)*270.0e+6;
            if(DI_atom != DI_atom) DI_atom = 0.;
            GracePrintf("G0.s3 point %10.40f, %10.40f", xxx, DI_atom);
            GracePrintf("G2.s2 point %10.40f, %10.40f", xxx, DI_atom);
            DI_atom=scale_DI2 * y2arr_S[i]*pow(xxx, 3)*270.0e+6;
            if(DI_atom != DI_atom) DI_atom = 0.;
            GracePrintf("G2.s3 point %10.40f, %10.40f", xxx, DI_atom);
        }
    
    //==============================================================================================
    GracePrintf("FOCUS G0");
    GracePrintf("AUTOSCALE YAXES");
    GracePrintf("FOCUS G2");
    GracePrintf("AUTOSCALE YAXES");

    //==============================================================================================
    // add vertical lines where Ly-c is
    //==============================================================================================
    G0_y_min=(G0_y_min == 0.0 ? 2.0 : G0_y_min>0.0 ? 0.2*G0_y_min : 4.0*G0_y_min);
    G0_y_max=(G0_y_max == 0.0 ? 2.0 : G0_y_max>0.0 ? 4.0*G0_y_max : 0.2*G0_y_max);
    G2_y_min=(G2_y_min == 0.0 ? 2.0 : G2_y_min>0.0 ? 0.2*G2_y_min : 4.0*G2_y_min);
    G2_y_max=(G2_y_max == 0.0 ? 2.0 : G2_y_max>0.0 ? 4.0*G2_y_max : 0.2*G2_y_max);

    if(Get_initial_def_PDE().include_Atomic_Source_term || Get_initial_def_PDE().include_Lyc_absorption)
    {
        add_vertical_lines_H_He("g0.s5", initial_def_PDE_vars().include_HeII, G0_y_min, G0_y_max);
        add_vertical_lines_H_He("g2.s5", initial_def_PDE_vars().include_HeII, G2_y_min, G2_y_max);
    }
    
    if(Get_initial_def_PDE().include_photon_injection_decay)
    {
        double xav=Get_initial_def_PDE().x_dec/(1.0+zout);
        add_vertical_line("g0.s6", xav, G0_y_min, G0_y_max);
        add_vertical_line("g2.s6", xav, G2_y_min, G2_y_max);
    }
    
    //==============================================================================================
    //
    // temperature part I
    //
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
        if(DTg_Tg != DTg_Tg) DTg_Tg = 0.;
        
        GracePrintf("G1.s0 point %10.40f, %10.40f", xxx, DTg_Tg);
        GracePrintf("G3.s0 point %10.40f, %10.40f", xxx, DTg_Tg);

        //==========================================================================================
        // check what is maximum and minimum
        //==========================================================================================
        G1_y_max=max(G1_y_max, DTg_Tg); G1_y_min=min(G1_y_min, DTg_Tg);
        G3_y_max=max(G3_y_max, DTg_Tg); G3_y_min=min(G3_y_min, DTg_Tg);
    }
    
    GracePrintf("FOCUS G1");
    GracePrintf("AUTOSCALE YAXES");
    GracePrintf("FOCUS G3");
    GracePrintf("AUTOSCALE YAXES");
    
    //==============================================================================================
    //
    // temperature part II (after rescaling...)
    //
    //==============================================================================================
    for (int i = 0; i < (int)xarr.size(); i++)
    {
        double xxx=xarr[i];
        if(xxx<=10.0) continue;
        if(abs(yarr[i])<=1.0e-60) continue;  // do not plot noise...
        
        double DTg_Tg=compute_Tg_x(xxx, yarr[i], define_PDE::Get_Tg_fac())-1.0;
        //------------------------------------------------------------------------------------------
        // JC mod Oct 14th, 2013: slightly different though!
        //------------------------------------------------------------------------------------------
        //double DTg_Tg=compute_DTg_x(xxx, yarr[i], define_PDE::Get_Tg_fac());
        //------------------------------------------------------------------------------------------
        if(DTg_Tg != DTg_Tg) DTg_Tg = 0.;
        if(xxx<=150.0)
        {
            GracePrintf("G1.s0 point %10.40f, %10.40f", xxx, DTg_Tg);

            //======================================================================================
            // check what is maximum and minimum
            //======================================================================================
            G1_y_max=max(G1_y_max, DTg_Tg); G1_y_min=min(G1_y_min, DTg_Tg);
        }

        if(xxx<=300.0)
        {
            GracePrintf("G3.s0 point %10.40f, %10.40f", xxx, DTg_Tg);
            G3_y_max=max(G3_y_max, DTg_Tg); G3_y_min=min(G3_y_min, DTg_Tg);
        }
    }
    
    GracePrintf("FOCUS G1");
    if(auto_scale_full) GracePrintf("AUTOSCALE YAXES");
    GracePrintf("FOCUS G3");
    GracePrintf("AUTOSCALE YAXES");

    //==============================================================================================
    // add vertical lines where Ly-c is
    //==============================================================================================
    G1_y_min=(G1_y_min == 0.0 ? 2.0 : G1_y_min>0.0 ? 0.2*G1_y_min : 4.0*G1_y_min);
    G1_y_max=(G1_y_max == 0.0 ? 2.0 : G1_y_max>0.0 ? 4.0*G1_y_max : 0.2*G1_y_max);
    G3_y_min=(G3_y_min == 0.0 ? 2.0 : G3_y_min>0.0 ? 0.2*G3_y_min : 4.0*G3_y_min);
    G3_y_max=(G3_y_max == 0.0 ? 2.0 : G3_y_max>0.0 ? 4.0*G3_y_max : 0.2*G3_y_max);

    if(Get_initial_def_PDE().include_Atomic_Source_term || Get_initial_def_PDE().include_Lyc_absorption)
    {
        add_vertical_lines_H_He("g1.s5", initial_def_PDE_vars().include_HeII, G1_y_min, G1_y_max);
        add_vertical_lines_H_He("g3.s5", initial_def_PDE_vars().include_HeII, G3_y_min, G3_y_max);
    }
    
    if(Get_initial_def_PDE().include_photon_injection_decay)
    {
        double xav=Get_initial_def_PDE().x_dec/(1.0+zout);
        add_vertical_line("g1.s6", xav, G1_y_min, G1_y_max);
        add_vertical_line("g3.s6", xav, G3_y_min, G3_y_max);
    }
    
    //==============================================================================================
    // write output to disc if needed
    //==============================================================================================
    if(write_to_disk)
    {
        string namef=path+"./temp/JPEG/sol"+exten+"."+int_to_string(output_count, 5)+".jpg";
        string command="PRINT TO \""+namef+"\"";
        GracePrintf(command.c_str());
        GracePrintf("PRINT");
    }
    
    //==============================================================================================
    // refresh figure
    //==============================================================================================
    GracePrintf("redraw");

    free_spline_JC(mem);
    
    //if(zout < 5000.0) wait_f_r();

    return;
}

//==================================================================================================
// output figure
//==================================================================================================
void output_Grace_normal_output(double zout, bool write_to_disk,
                                const vector<double> &xarr, vector<double> &yarr, vector<double> &yarrII,
                                const vector<double> &x2arr, vector<double> &y2arr, vector<double> &y2arr_S,
                                string exten, int output_count,
                                int Te_mode, string path)
{
    //==============================================================================================
    // Title with redshift info (just for Graph 0)
    //==============================================================================================
    GracePrintf("CLEAR STRING");
    write_title_string(0.65, 0.95, 1.2, Te_mode);
    write_redshift_info("0.25, 0.915", "0.96", zout);

    //==============================================================================================
    // preparations for G0
    //==============================================================================================
    kill_all_data("G0", 4);
    set_linestyle("G0.s0", 1, 1.5, 1);
    set_linestyle("G0.s1", 2, 1.0, 3);
    set_linestyle("G0.s2", 4, 2.0, 3);
    set_linestyle("G0.s3", 4, 1.0, 4);
    set_linestyle("G0.s4", 2, 1.5, 3);

    if(print_sel=="DIx")
    {
        GracePrintf("G0.s0 LEGEND \"\\4Total Signal\"");
        GracePrintf("G0.s1 LEGEND \"\\4Temperature removed\"");
        
        if(Get_initial_def_PDE().include_Atomic_Source_term)
        {
            GracePrintf("G0.s2 LEGEND \"\\4Atomic emission (rescaled)\"");
            GracePrintf("G0.s3 LEGEND \"\\4Atomic emission (rescaled, simple)\"");
        }

        GracePrintf("G0.s4 LEGEND \"\\41. correction\"");
    }
    
    //==============================================================================================
    // preparations for G1
    //==============================================================================================
    kill_all_data("G1", 4);
    set_linestyle("G1.s0", 1, 1.5, 1);
    set_linestyle("G1.s1", 2, 1.0, 3);
    set_linestyle("G1.s2", 4, 1.5, 3);
    set_linestyle("G1.s4", 2, 1.5, 3);

    //==============================================================================================
    // effective temperature shift with respect to photon number
    //==============================================================================================
    double DelTeffN=define_PDE::Get_DTg_eff_N()/define_PDE::Get_Tg();
    
    //==============================================================================================
    // find index with x~5 and compute G(x) [used as criterion to shift temperature]
    //==============================================================================================
    int index_x5=xarr.size()-2;
    //do index_x5--;
    //while(xarr[index_x5]>=1.0);
    double xref=xarr[index_x5];
    double munorm=compute_mu(xref,
                             yarr[index_x5]+temperature_shift(xref, DelTeffN),
                             define_PDE::Get_Tg()*(1.0+DelTeffN),
                             define_PDE::Get_Te());
    
    //==============================================================================================
    // find maximum of DI and then compare with DI_atomic
    //==============================================================================================
    double DI1max=find_maximum_DI(50.0, xarr, yarr);
    double DI2max=find_maximum_DI(50.0, x2arr, y2arr);
    double scale_DI2=(DI2max>=1.0e-30 ? DI1max/DI2max : 1.0);
    if(scale_DI2!=1.0) cout << " factor = " << scale_DI2 << endl;
    
    //==============================================================================================
    // approximations for mu following C13 (arXiv:1312.6030)
    //==============================================================================================
    //double xc=8.599e-3*sqrt(zout/2.0e+6);
    double xc=compute_xc(define_PDE::Get_Tg(), define_PDE::Get_Np(),
                         define_PDE::Get_NHeII(), define_PDE::Get_NHeIII());
    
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
    // distortion from atomic transitions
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
        if(DTg_Tg != DTg_Tg) DTg_Tg = 0.;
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
        if(DTg_Tg != DTg_Tg) DTg_Tg = 0.;
        if(xxx<=150.0) GracePrintf("G1.s0 point %10.40f, %10.40f", xxx, DTg_Tg);
    }
    
    //==============================================================================================
    // add vertical lines where Ly-c is
    //==============================================================================================
    if(Get_initial_def_PDE().include_Atomic_Source_term || Get_initial_def_PDE().include_Lyc_absorption)
        add_vertical_lines_H_He("g1.s1", initial_def_PDE_vars().include_HeII);
    
    if(Get_initial_def_PDE().include_photon_injection_decay)
    {
        double xav=Get_initial_def_PDE().x_dec/(1.0+zout);
        add_vertical_line("g1.s2", xav);
    }

    
    //==============================================================================================
    // write output to disc if needed
    //==============================================================================================
    if(write_to_disk)
    {
        string namef=path+"./temp/JPEG/sol"+exten+"."+int_to_string(output_count, 5)+".jpg";
        string command="PRINT TO \""+namef+"\"";
        GracePrintf(command.c_str());
        GracePrintf("PRINT");
    }
    
    //==============================================================================================
    // refresh figure
    //==============================================================================================
    GracePrintf("redraw");
    
    free_spline_JC(mem);
    
    //if(zout < 5000.0) wait_f_r();
    
    return;
}

//==================================================================================================
void output_Grace(double zout, bool write_to_disk,
                  const vector<double> &xarr, vector<double> &yarr, vector<double> &yarrII,
                  const vector<double> &x2arr, vector<double> &y2arr, vector<double> &y2arr_S,
                  string exten, int output_count,
                  int Te_mode, string path)
{
    if(xarr.back()>160.0 && Get_initial_def_PDE().include_photon_injection_decay)
        output_Grace_high_frequency_case(zout, write_to_disk,
                                         xarr, yarr, yarrII,
                                         x2arr, y2arr, y2arr_S,
                                         exten, output_count, Te_mode, path);

    else output_Grace_normal_output(zout, write_to_disk,
                                    xarr, yarr, yarrII,
                                    x2arr, y2arr, y2arr_S,
                                    exten, output_count, Te_mode, path);

    return;
}

void output_Grace(double zout, bool write_to_disk,
                  const vector<double> &xarr, vector<double> &yarr,
                  const vector<double> &x2arr, vector<double> &y2arr, vector<double> &y2arr_S,
                  string exten, int output_count,
                  int Te_mode, string path)
{
    vector<double> yarrII(0);

    output_Grace(zout, write_to_disk,
                 xarr, yarr, yarrII,
                 x2arr, y2arr, y2arr_S,
                 exten, output_count, Te_mode, path);

    return;
}

//==================================================================================================
//==================================================================================================
