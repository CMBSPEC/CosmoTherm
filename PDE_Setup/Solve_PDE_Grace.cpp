//======================================================================
// support for grace
//======================================================================
#include <grace_np.h>

//===================================================================
// grace output
//===================================================================
void prepare_Grace(bool write_to_disk)
{
	if (GraceOpen(2048) == -1) 
	{
		cerr << " can't run grace " << endl; 
		exit(-1);
	}
	
    GracePrintf("PAGE SIZE 800, 600");
    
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
    
    GracePrintf("ARRANGE(2, 1, 0.1, 0.1, 0.25)");

	//===============================================================
	// Send some initialization commands to Grace 
	//===============================================================
    GracePrintf("FOCUS G0");
	GracePrintf("XAXIS LABEL \"\\1x\"");
	GracePrintf("YAXIS LABEL \"\\1x\\S\\03\\N \\xD\\1n\\s\\1x\"");
	GracePrintf("YAXIS LABEL CHAR SIZE 0.9");
	GracePrintf("YAXIS TICKLABEL CHAR SIZE 0.95");
	GracePrintf("XAXIS LABEL CHAR SIZE 0.9");
	GracePrintf("XAXIS TICKLABEL CHAR SIZE 0.95");
    
	//===============================================================
	// Send some initialization commands to Grace 
	//===============================================================
	GracePrintf("world xmax 201.0");
	GracePrintf("world xmin 0.000099");
	GracePrintf("world ymax  2.0e-3");
	GracePrintf("world ymin -1.5e-3");
	GracePrintf("view xmin 0.18");
	GracePrintf("view xmax 1.25");
//	GracePrintf("view ymin 0.56");
//	GracePrintf("view ymax 0.94");

    GracePrintf("world xmax 150.0");
	GracePrintf("world xmin 0.5");
    GracePrintf("world ymax  4.00001e-9");
	GracePrintf("world ymin -1.0e-8");
    
	GracePrintf("XAXES SCALE LOGARITHMIC");
	GracePrintf("YAXES SCALE NORMAL");
	//GracePrintf("YAXES SCALE LOGARITHMIC");
	GracePrintf("TITLE SIZE 1.0");
	GracePrintf("SUBTITLE SIZE 0.88");
	
	GracePrintf("xaxis tick major 10");
	GracePrintf("xaxis tick minor 1");
	GracePrintf("yaxis tick major 10");
	GracePrintf("yaxis tick minor 1");

	GracePrintf("xaxis tick major 10");
	GracePrintf("xaxis tick minor 1");
	GracePrintf("yaxis tick major 2.0e-9");
	GracePrintf("yaxis tick minor 1.0e-9");    

	//===============================================================
	// Send some initialization commands to Grace 
	//===============================================================
    GracePrintf("FOCUS G1");
	GracePrintf("XAXIS LABEL \"\\1x\"");
	GracePrintf("YAXIS LABEL \"\\xD\\1T\\s\\xg\\N /\\1T\\s\\xg\"");
	GracePrintf("YAXIS LABEL CHAR SIZE 0.9");
	GracePrintf("YAXIS TICKLABEL CHAR SIZE 0.95");
	GracePrintf("XAXIS LABEL CHAR SIZE 0.9");
	GracePrintf("XAXIS TICKLABEL CHAR SIZE 0.95");
    
	//===============================================================
	// Send some initialization commands to Grace 
	//===============================================================
	GracePrintf("view xmin 0.18");
	GracePrintf("view xmax 1.25");

	GracePrintf("XAXES SCALE LOGARITHMIC");
	GracePrintf("YAXES SCALE NORMAL");
	//GracePrintf("YAXES SCALE LOGARITHMIC");
	GracePrintf("TITLE SIZE 1");    

	//===============================================================
	// normal setting
	//===============================================================
	GracePrintf("world xmax 201.0");
	GracePrintf("world xmin 0.000099");
	GracePrintf("world ymax  2.0e-3");
	GracePrintf("world ymin -1.5e-3");
    
    GracePrintf("xaxis tick major 10");
	GracePrintf("xaxis tick minor 1");
	GracePrintf("yaxis tick major 10");
	GracePrintf("yaxis tick minor 1");

	//===============================================================
	// setting for movie
	//===============================================================    
/*    GracePrintf("world xmax 50.0");
	GracePrintf("world xmin 0.0001");
	GracePrintf("world ymax  4.0e-8");
	GracePrintf("world ymin -4.0e-8");

    GracePrintf("xaxis tick major 10");
	GracePrintf("xaxis tick minor 1");
	GracePrintf("yaxis tick major 2.0e-8");
	GracePrintf("yaxis tick minor 1.0e-8");
*/    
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


//===================================================================
// output figure
//===================================================================
void output_Grace(double zout, bool write_to_disk,
                  vector<double> &xarr, vector<double> &yarr,
                  string exten, int output_count, 
                  int Te_mode, string path)
{
	//===============================================================
	GracePrintf("KILL G0.S0");
	GracePrintf("KILL G0.S1");
	GracePrintf("KILL G0.S2");
	GracePrintf("KILL G0.S3");
	//
	GracePrintf("G0.s0 LINEWIDTH 1");
	GracePrintf("G0.s0 on");
	//
	GracePrintf("G0.s1 COLOR 1");
	GracePrintf("G0.s1 LINESTYLE 2");
	GracePrintf("G0.s1 on");
	//
	GracePrintf("G0.s2 COLOR 2");
	GracePrintf("G0.s2 LINESTYLE 3");
	GracePrintf("G0.s2 on");
	//
	GracePrintf("G0.s3 COLOR 4");
	GracePrintf("G0.s3 LINESTYLE 4");
	GracePrintf("G0.s3 on");
	
	//===============================================================
	GracePrintf("KILL G1.S0");
	GracePrintf("KILL G1.S1");
	GracePrintf("KILL G1.S2");
	GracePrintf("KILL G1.S3");
	//
	GracePrintf("G1.s0 LINEWIDTH 1");
	GracePrintf("G1.s0 on");
	//
	GracePrintf("G1.s1 COLOR 1");
	GracePrintf("G1.s1 LINESTYLE 2");
	GracePrintf("G1.s1 on");
	//
	GracePrintf("G1.s2 COLOR 2");
	GracePrintf("G1.s2 LINESTYLE 3");
	GracePrintf("G1.s2 on");

    vector<double> K=def_PDE_thermalization_Get_Kx();
    const vars_PDE_def *DEF=&Get_def_PDE_Data();
    
//    double phi=Tg/Te;
    
    //==============================================================================================
    // effective temperature with respect to photon number
    //==============================================================================================
    double DelTeffN=def_PDE_thermalization_Get_DTg_eff_Num()/def_PDE_thermalization_Get_Tg();

    //==============================================================================================
    // find index with x~5 and compute G(x) [used as criterion to shift temperature]
    //==============================================================================================
    int index_x5=yarr.size()-2;
//    do index_x5--;
//    while(xarr[index_x5]>=1.0);
    double xref=xarr[index_x5];
    double munorm=compute_mu(xref,
                             yarr[index_x5]+temperature_shift(xref, DelTeffN),
                             def_PDE_thermalization_Get_Tg()*(1.0+DelTeffN),
                             def_PDE_thermalization_Get_Te());

    //double xc=8.599e-3*sqrt(zout/2.0e+6);
    double xc=compute_xc(def_PDE_thermalization_Get_Tg(),
                         def_PDE_thermalization_Get_Np(),
                         def_PDE_thermalization_Get_NHeII(),
                         def_PDE_thermalization_Get_NHeIII());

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
    
	//===============================================================
	for (int i = 0; i < (int)xarr.size(); i++) 
	{
		double xxx=xarr[i];
//		double exp_x=exp(-xxx), n_pl=exp_x/(1.0-exp_x);
        double DTg_Tg=compute_Tg_x(xxx, yarr[i], def_PDE_thermalization_Get_Tg_fac())-1.0;
//        double DTg_Tg=compute_DTg_x(xxx, yarr[i], def_PDE_thermalization_Get_Tg_fac()); // JC mod Oct 14th, 2013: different though!
//		double mu=log(1.0/(n_pl+yarr[i])+1.0)-xxx;
//		double Dnu=yarr[i]*pow(xxx, 3);
//        double DI_em=xxx*K[i]*( 1.0 - (n_pl+yarr[i])*(pow(exp_x, -phi)-1.0) );
        
        //===============================================================
        // shift by number conservation
        //===============================================================
        //double Dnueff=temperature_shift(xxx, DelTeffN)*pow(xxx, 3); // JC mod Oct 13th, 2013
        
        double mucorr=compute_mu(xxx,
                                 yarr[i]+temperature_shift(xxx, DelTeffN),
                                 def_PDE_thermalization_Get_Tg()*(1.0+DelTeffN),
                                 def_PDE_thermalization_Get_Te());
        
        double muappr0=munorm*exp(-xc/xxx)/normfac0;
        //
        double muappr1a=munorm*exp(-xc/xxx)/normfaca;
        muappr1a*=Aa+dlogmudy_a*log(xxx/xc);
        //
        double muappr1b=munorm*exp(-xc/xxx)/normfacb;
        muappr1b*=Ab+dlogmudy_b*log(xxx/xc);
        muappr1b+=D_mu_func(xxx, xc)*dlogmudy_b*munorm/normfacb;
        
		GracePrintf("G1.s0 point %10.16f, %10.16f", xxx, DTg_Tg);
		//GracePrintf("G0.s0 point %10.16f, %10.16f", xxx, mu);
		
//        GracePrintf("G0.s0 point %10.16f, %10.16f", xxx, Dnu+Dnueff);
//		  GracePrintf("G0.s1 point %10.16f, %10.16f", xxx, Dnu);

        GracePrintf("G0.s0 point %10.16f, %10.16f", xxx, mucorr);
		GracePrintf("G0.s1 point %10.16f, %10.16f", xxx, muappr0);
		GracePrintf("G0.s2 point %10.16f, %10.16f", xxx, muappr1a);
		GracePrintf("G0.s3 point %10.16f, %10.16f", xxx, muappr1b);

//		GracePrintf("G0.s0 point %10.16f, %10.16f", xxx, K[i]);
//		GracePrintf("G0.s0 point %10.16f, %10.16f", xxx, DI_em*1.0e+20);
        
//        double xe=xxx, exp_xe=exp(-xe), n_ple=exp_xe/(1.0-exp_xe);
//        yt=pow(xe, 3)*Dye*n_ple*xe/(1.0-exp_xe)*(xe*(1.0+exp_xe)/(1.0-exp_xe)-4.0);        
//		yt=yarr[i]/n_pl;        
//		GracePrintf("g0.s1 point %10.16f, %10.16f", xxx, yt);
        
//        yt=pow(xe, 3)*superposition_of_bb(xxx, 1.0, Dye);
//		GracePrintf("g0.s2 point %10.16f, %10.16f", xxx, yt);
    }

    string command, dumstr;
    
    if(write_to_disk) 
    {
        string namef=path+"./temp/JPEG/sol"+exten+"."+int_to_string(output_count, 5)+".jpg";
        command="PRINT TO \""+namef+"\"";
        GracePrintf(command.c_str());
    }
    
	GracePrintf("FOCUS G0");

    std::ostringstream strT, strTb;
    strT.width(3);
    
    if(Te_mode==0) command="TITLE \"No energy injection\"";
    else if(Te_mode==1) 
    {
        command="TITLE \"Annihilating particles";
        strT << DEF->f_ann;
        dumstr= strT.str();
        command+=" ( \\1f\\0\\sann\\N = " + dumstr + " )\"";
    }        
    else if(Te_mode==2) 
    {
        command="TITLE \"Decaying particles";
        strT << 1.0/DEF->Gamma_X;
        strTb << DEF->f_ann;
        dumstr= strT.str();
        command+=" ( \\1t\\0\\sX\\N = " + dumstr + " / ";
        dumstr= strTb.str();
        command+="\\1f\\0\\sX\\N = " + dumstr + " )\"";
    }        
    else if(Te_mode==3)
    {
        command="TITLE \"Quasi-instantaneous energy release";
        strT << DEF->f_ann;
        strTb << DEF->z_h;
        dumstr= strT.str();
        command+=" ( \\1f\\0\\s\\xd\\0\\N = " + dumstr + " / ";
        dumstr= strTb.str();
        command+="\\1z\\0\\sh\\N = " + dumstr + " )\"";
    }        
    else if(Te_mode==4)
    {
        command="TITLE \"Dissipation of acoustic modes (Hu1994)";
        strT << DEF->f_ann;
        strTb << DEF->z_h;
        dumstr= strT.str();
        command+=" ( \\1f\\0\\s\\xd\\0\\N = " + dumstr + " / ";
        dumstr= strTb.str();
        command+="\\1z\\0\\sh\\N = " + dumstr + " )\"";
    }        
    else if(Te_mode==5)
    {
        command="TITLE \"Specified heating rate for electrons";
        strT << DEF->f_ann;
        strTb << DEF->z_h;
        dumstr= strT.str();
        command+=" ( \\1f\\0\\s\\xd\\0\\N = " + dumstr + " / ";
        dumstr= strTb.str();
        command+="\\1z\\0\\sh\\N = " + dumstr + " )\"";
    }        
    else if(Te_mode==6)
    {
        command="TITLE \"Dissipation of acoustic modes (CKS2012)";
        strT << DEF->nS;
        strTb << DEF->nrun;
        dumstr= strT.str();
        command+=" ( \\1n\\0\\sS\\0\\N = " + dumstr + " / ";
        dumstr= strTb.str();
        command+="\\1n\\0\\srun\\N = " + dumstr + " )\"";
    }        
	GracePrintf(command.c_str());
    
	std::ostringstream strs;
	strs.width(3);
	strs << scientific << zout;
	dumstr= strs.str();
    command="SUBTITLE \"\\1z\\0 = "+dumstr+"   ||   ";

	std::ostringstream strs2;
	strs2.width(3);
    strs2 << scientific << DEF->Te/DEF->Tg-1.0;
	dumstr=strs2.str();
    command+="\\xD\\1T\\s\\0e\\N / \\1T\\s\\xg\\N\\0 = "+dumstr+"   ||   ";

	std::ostringstream strs4;
	strs4.flush();
    strs4.width(3);
    strs4 << scientific << def_PDE_thermalization_Get_Tg_eff()/DEF->Tz-1.0;
	dumstr=strs4.str();
    command+="\\xD\\1T\\s\\0eff\\N / \\1T\\s\\1z\\N\\0 = "+dumstr+"   ||   ";
    
	std::ostringstream strs3;
	strs3.width(3);
    strs3 << scientific << DEF->ye;
	dumstr=strs3.str();
    command+="\\1y\\s\\0e\\N = "+dumstr+"\"";

	GracePrintf(command.c_str());
    GracePrintf("AUTOSCALE YAXES");
    
	GracePrintf("FOCUS G1");
    GracePrintf("AUTOSCALE YAXES");

    if(write_to_disk) GracePrintf("PRINT");
	GracePrintf("redraw");
		
	//wait_f_r();

	return;
}			


