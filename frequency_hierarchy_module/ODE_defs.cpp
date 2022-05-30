//============================================================================//
// Author: Tom Kite (April 2022)
// Last modification: May 2022
// University of Manchester
// All rights reserved.
//============================================================================//

#include "freq_hierarchy.hpp"

//============================================================================//
// yn setups
//============================================================================//
void y0_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y{ state[0] };
    double mu{ state[1] };
    //double theta{ state[2] };
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    if (col < 0)
    {
        f[0] = heating->eval(z)/4.0/(-jacobian) - 4.0*y;
        f[1] = FH_constants::gamma_rho*16.0*y - FH_constants::gamma_N*xc*mu;
        f[2] = FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;
    }
    else if (col == 0)
    {
        f[0] = -4.0;
        f[1] = FH_constants::gamma_rho*16.0;
    }
    else if (col == 1)
    {
        f[1] = -FH_constants::gamma_N*xc;
        f[2] = FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc;
    }

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

void y1_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y   = (col < 0) ? state[0] : (col == 0) ? 1.0  : 0.0;
    double y1  = (col < 0) ? state[1] : (col == 1) ? 1.0  : 0.0;
    double mu  = (col < 0) ? state[number_eqs-2] : (col == number_eqs-2) ? 1.0 : 0.0;
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    f[0] += 7.8713731936994015*y + 35.958152552403330033*y1;
    f[1] += -8.490692110779487587*y - 26.125434863074988453*y1;
    f[2] += 3.4698143122146871631*y - 55.08907224609559488*y1;
    // Photon injection
    f[number_eqs-2] -= FH_constants::gamma_N*xc*mu;
    f[number_eqs-1] += FH_constants::gamma_T*xc*mu;
    // Heating
    if (col < 0)
        f[0] += heating->eval(z)/(-jacobian)/4.0;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

void y3_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y   = (col < 0) ? state[0] : (col == 0) ? 1.0  : 0.0;
    double y1  = (col < 0) ? state[1] : (col == 1) ? 1.0  : 0.0;
    double y2  = (col < 0) ? state[2] : (col == 2) ? 1.0  : 0.0;
    double y3  = (col < 0) ? state[3] : (col == 3) ? 1.0  : 0.0;
    double mu  = (col < 0) ? state[number_eqs-2] : (col == number_eqs-2) ? 1.0 : 0.0;
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    f[0] = 9.81459003001973826*y + 10.03171979191351541*y1 + 7.82773582187999794*y2 + 109.392650931622098*y3;
    f[1] = -11.18524344238977199*y + 3.04625373337736423*y1 + 8.92070137116385257*y2 - 177.225131909663864*y3;
    f[2] = 1.6009429962226173*y - 13.0294826116446865*y1 - 2.06123935881364866*y2 + 168.4476718430167126*y3;
    f[3] = -0.328396359250606894*y + 0.424437294632993339*y1 - 14.82660655505772119*y2 - 80.39968464917849*y3;
    f[4] = 0.549655894585322528*y - 2.64964143752293149*y1 + 0.781055384284768098*y2 - 113.2599874826140538*y3;
    // Photon injection
    f[number_eqs-2] -= FH_constants::gamma_N*xc*mu;
    f[number_eqs-1] += FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;
    // Heating
    if (col < 0)
        f[0] += heating->eval(z)/(-jacobian)/4.0;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

void y5_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y   = (col < 0) ? state[0] : (col == 0) ? 1.0  : 0.0;
    double y1  = (col < 0) ? state[1] : (col == 1) ? 1.0  : 0.0;
    double y2  = (col < 0) ? state[2] : (col == 2) ? 1.0  : 0.0;
    double y3  = (col < 0) ? state[3] : (col == 3) ? 1.0  : 0.0;
    double y4  = (col < 0) ? state[4] : (col == 4) ? 1.0  : 0.0;
    double y5  = (col < 0) ? state[5] : (col == 5) ? 1.0  : 0.0;
    double mu  = (col < 0) ? state[number_eqs-2] : (col == number_eqs-2) ? 1.0 : 0.0;
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    f[0] = 10.3629126192929358*y + 7.37081725553498604*y1 + 7.7205553978995895*y2 + 18.6272188286601094*y3 + 31.9563865192449516*y4 + 454.34731053760927*y5;
    f[1] = -12.2297923108402135*y + 8.6611996172664898*y1 + 7.9943238074002682*y2 - 13.4349673291950241*y3 - 27.423596351096774*y4 - 1040.04008130610043*y5;
    f[2] = 2.5834492578068083*y - 18.8714175723202266*y1 - 0.029213774510651821*y2 + 23.745991207506219*y3 + 27.325893557335958*y4 + 1306.94690035554337*y5;
    f[3] = -0.83359897060586887*y + 3.8521132546831435*y1 - 16.7489984151983068*y2 - 13.0709755121626351*y3 - 6.388584804668676*y4 - 1007.6378725112368*y5;
    f[4] = 0.136988344918700903*y - 1.13018474587277881*y1 + 0.93698232265632971*y2 - 14.9041108721161198*y3 - 0.22261323432836523*y4 + 512.47101926722584*y5;
    f[5] = -0.0073235946395099088*y + 0.15284903142126393*y1 - 0.24149066395436696*y2 - 0.74668227837617208*y3 - 23.348573642680831*y4 - 163.297012148131672*y5;
    f[6] = -0.070791159366374643*y - 0.198203324395852992*y1 + 2.0608785899519918*y2 - 1.21282382384422136*y3 - 10.6389002588273229*y4 - 351.79057406875252*y5;
    // Photon injection
    f[number_eqs-2] -= FH_constants::gamma_N*xc*mu;
    f[number_eqs-1] += FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;
    // Heating
    if (col < 0)
        f[0] += heating->eval(z)/(-jacobian)/4.0;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

void y7_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y   = (col < 0) ? state[0] : (col == 0) ? 1.0  : 0.0;
    double y1  = (col < 0) ? state[1] : (col == 1) ? 1.0  : 0.0;
    double y2  = (col < 0) ? state[2] : (col == 2) ? 1.0  : 0.0;
    double y3  = (col < 0) ? state[3] : (col == 3) ? 1.0  : 0.0;
    double y4  = (col < 0) ? state[4] : (col == 4) ? 1.0  : 0.0;
    double y5  = (col < 0) ? state[5] : (col == 5) ? 1.0  : 0.0;
    double y6  = (col < 0) ? state[6] : (col == 6) ? 1.0  : 0.0;
    double y7  = (col < 0) ? state[7] : (col == 7) ? 1.0  : 0.0;
    double mu  = (col < 0) ? state[number_eqs-2] : (col == number_eqs-2) ? 1.0 : 0.0;
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    f[0] = 10.239896397054703*y + 7.0611917196798501*y1 + 11.0845931999025011*y2 + 17.695700936880063*y3 + 10.693198759950508*y4 + 3.15545574002036*y5 + 78.60960303715046*y6 + 2454.508414157811*y7;
    f[1] = -11.891396233466161*y + 9.310668964133013*y1 - 1.0472337543588642*y2 - 8.841328563654354*y3 + 30.40845413735606*y4 + 56.87221226716226*y5 - 172.9190109124546*y6 - 7198.917367177554*y7;
    f[2] = 2.10714578023678*y - 19.55342092670439*y1 + 12.453374255167958*y2 + 14.948927244483311*y3 - 53.31791790773031*y4 - 71.43981431272579*y5 + 312.6139184491309*y6 + 11254.990685073885*y7;
    f[3] = -0.4198498363989989*y + 4.248328926405859*y1 - 27.38622871798903*y2 - 3.458698428926817*y3 + 63.02446358786419*y4 + 49.78980235267001*y5 - 341.9288292516448*y6 - 11211.407438897193*y7;
    f[4] = -0.0993690350012076*y - 1.238121796810065*y1 + 6.889285729764088*y2 - 21.5842944907289*y3 - 39.48941337891604*y4 - 7.153660622979777*y5 + 245.9492352545765*y6 + 7671.534932955723*y7;
    f[5] = 0.08104065844071824*y + 0.13726811323596923*y1 - 2.408093270247381*y2 + 2.31249103435499*y3 - 8.850657624739914*y4 - 8.919802500359639*y5 - 105.74014089530181*y6 - 3681.693821945026*y7;
    f[6] = -0.02043591717229318*y + 0.01978205500115984*y1 + 0.4840843657780638*y2 - 0.8699694350613628*y3 - 3.300184948595779*y4 - 24.16497959236506*y5 + 20.31969321203818*y6 + 1244.2674698945502*y7;
    f[7] = 0.002168465456422468*y - 0.006810000095781551*y1 - 0.04642109058114817*y2 + 0.13962314988844123*y3 + 0.3348290574378131*y4 - 0.7953946702522861*y5 - 35.32667570466078*y6 - 287.4037519266106*y7;
    f[8] = 0.004480539467936617*y + 0.11828800517680926*y1 - 0.13088144002795545*y2 - 1.918628512847612*y3 + 2.785785940808542*y4 + 14.881599400805404*y5 - 8.839790352460392*y6 - 1377.5695744664379*y7;
    // Photon injection
    f[number_eqs-2] -= FH_constants::gamma_N*xc*mu;
    f[number_eqs-1] += FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;
    // Heating
    if (col < 0)
        f[0] += heating->eval(z)/(-jacobian)/4.0;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

void y9_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y   = (col < 0) ? state[0] : (col == 0) ? 1.0  : 0.0;
    double y1  = (col < 0) ? state[1] : (col == 1) ? 1.0  : 0.0;
    double y2  = (col < 0) ? state[2] : (col == 2) ? 1.0  : 0.0;
    double y3  = (col < 0) ? state[3] : (col == 3) ? 1.0  : 0.0;
    double y4  = (col < 0) ? state[4] : (col == 4) ? 1.0  : 0.0;
    double y5  = (col < 0) ? state[5] : (col == 5) ? 1.0  : 0.0;
    double y6  = (col < 0) ? state[6] : (col == 6) ? 1.0  : 0.0;
    double y7  = (col < 0) ? state[7] : (col == 7) ? 1.0  : 0.0;
    double y8  = (col < 0) ? state[8] : (col == 8) ? 1.0  : 0.0;
    double y9  = (col < 0) ? state[9] : (col == 9) ? 1.0  : 0.0;
    double mu  = (col < 0) ? state[number_eqs-2] : (col == number_eqs-2) ? 1.0 : 0.0;
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    f[0] = 10.24978374759731*y + 7.364415654769701*y1 + 10.8066460449612136*y2 + 12.82280555117012*y3 + 15.77594572863953*y4 + 46.5054956142829*y5 + 71.5629209966255*y6 - 123.792970129084*y7 - 485.188170167621*y8 + 13957.5232459023*y9;
    f[1] = -11.9388973010331*y + 8.35928757986426*y1 + 0.18282629990091*y2 + 6.5352987126049*y3 + 9.89701942693043*y4 - 81.5870949716249*y5 - 108.9271742184022*y6 + 659.131009481017*y7 + 1692.50421719857*y8 - 49336.7551772027*y9;
    f[2] = 2.20853808231667*y - 17.991522378479*y1 + 9.92543160462584*y2 - 10.41965504876753*y3 - 13.1605583763638*y4 + 159.346080974267*y5 + 148.061775845421*y6 - 1316.8274197878*y7 - 2723.71693027603*y8 + 92133.4782710411*y9;
    f[3] = -0.55079230920775*y + 2.60675920207401*y1 - 24.1997499541031*y2 + 23.3335892413501*y3 + 14.0668756492139*y4 - 196.387131287394*y5 - 107.0239930918842*y6 + 1659.20266015041*y7 + 2712.1660259447*y8 - 111872.503878435*y9;
    f[4] = 0.0148402574925847*y - 0.0428032819667217*y1 + 4.15926167664976*y2 - 41.1935904703858*y3 + 1.38360162087722*y4 + 174.901593680264*y5 + 26.960831364405*y6 - 1435.27411679093*y7 - 1756.48000732084*y8 + 96226.7649433896*y9;
    f[5] = 0.01038350296541876*y - 0.483196133624119*y1 - 0.7439193666732*y2 + 12.551755820266*y3 - 33.2170031560355*y4 - 105.1091395279549*y5 + 36.8387609635819*y6 + 885.670308798688*y7 + 708.178091752326*y8 - 60961.5345535793*y9;
    f[6] = 0.01091344350624251*y + 0.249931618113663*y1 - 0.244879051892528*y2 - 4.69537576559259*y3 + 7.16175114294753*y4 + 12.2777202444529*y5 - 45.6320076125068*y6 - 377.693552421612*y7 - 123.211707129171*y8 + 28886.9533436257*y9;
    f[7] = -0.0077112708140746*y - 0.0650868093116263*y1 + 0.180342374826692*y2 + 1.118593221307283*y3 - 2.85203696422966*y4 - 10.31138497206101*y5 - 13.6919496367968*y6 + 96.0191493889898*y7 - 26.7825265544534*y8 - 10144.28191293349*y9;
    f[8] = 0.00204008728084046*y + 0.0093443047636143*y1 - 0.0462647046544177*y2 - 0.159396692629474*y3 + 0.637269936555482*y4 + 1.59350839316693*y5 - 4.62778133372859*y6 - 55.0739693209514*y7 - 1.122090621529485*y8 + 2576.47461551342*y9;
    f[9] = -0.00024580460936195*y - 0.000573713627508568*y1 + 0.00545930467550199*y2 + 0.01042773583447075*y3 - 0.0725140194916322*y4 - 0.1157318252390657*y5 + 0.590516671375674*y6 + 1.6878079896218*y7 - 43.2783825610003*y8 - 463.394102165235*y9;
    f[10] = 0.00642937852303192*y - 0.036731076244326*y1 - 0.140929816640662*y2 + 0.535318314880792*y3 + 2.12703267334689*y4 - 6.2408602266696*y5 - 23.0374511366589*y6 + 38.9443953166476*y7 + 262.939683558964*y8 - 5617.89531934503*y9;
    // Photon injection
    f[number_eqs-2] -= FH_constants::gamma_N*xc*mu;
    f[number_eqs-1] += FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;
    // Heating
    if (col < 0)
        f[0] += heating->eval(z)/(-jacobian)/4.0;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

void y11_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y   = (col < 0) ? state[0]  : (col == 0) ? 1.0  : 0.0;
    double y1  = (col < 0) ? state[1]  : (col == 1) ? 1.0  : 0.0;
    double y2  = (col < 0) ? state[2]  : (col == 2) ? 1.0  : 0.0;
    double y3  = (col < 0) ? state[3]  : (col == 3) ? 1.0  : 0.0;
    double y4  = (col < 0) ? state[4]  : (col == 4) ? 1.0  : 0.0;
    double y5  = (col < 0) ? state[5]  : (col == 5) ? 1.0  : 0.0;
    double y6  = (col < 0) ? state[6]  : (col == 6) ? 1.0  : 0.0;
    double y7  = (col < 0) ? state[7]  : (col == 7) ? 1.0  : 0.0;
    double y8  = (col < 0) ? state[8]  : (col == 8) ? 1.0  : 0.0;
    double y9  = (col < 0) ? state[9]  : (col == 9) ? 1.0  : 0.0;
    double y10 = (col < 0) ? state[10] : (col == 10) ? 1.0 : 0.0;
    double y11 = (col < 0) ? state[11] : (col == 11) ? 1.0 : 0.0;
    double mu  = (col < 0) ? state[number_eqs-2] : (col == number_eqs-2) ? 1.0 : 0.0;
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    f[0] = 10.2759023314391*y + 7.2535370574838*y1 - 3808.4614397114*y10 + 71151.64757022*y11 + 10.2319507849122*y2 + 14.357209431445*y3 + 24.3009451731574*y4 + 30.3347854506639*y5 - 26.07159588139*y6 - 49.14641525955*y7 + 602.2057065848*y8 + 1671.0770366444*y9;
    f[1] = -12.030477430469*y + 8.81220566471*y1 + 18940.567497685*y10 - 278947.11634892*y11 + 2.2008257755479*y2 + 0.14033612441702*y3 - 20.54735593206*y4 - 12.231664590522*y5 + 246.7140721334*y6 + 271.21558876289*y7 - 2404.3305511143*y8 - 5600.547092445*y9;
    f[2] = 2.3780941906393*y - 18.936172890594*y1 - 44982.44665412*y10 + 583529.1610006*y11 + 6.184352370655*y2 + 3.0989266944239*y3 + 44.12039078877*y4 + 10.004576297858*y5 - 532.39499711854*y6 - 389.91081255486*y7 + 5331.2616371945*y8 + 10072.995437626*y9;
    f[3] = -0.7556296209122*y + 3.8764094305648*y1 + 67587.52819942*y10 - 810225.7016582*y11 - 19.674353413584*y2 + 4.9699467765654*y3 - 56.24038678287*y4 + 9.37092037659*y5 + 741.6604134213*y6 + 286.75175247734*y7 - 7587.733517572*y8 - 11423.353241662*y9;
    f[4] = 0.19087042755848*y - 1.2510977109674*y1 - 71107.99935539*y10 + 817965.8969699*y11 + 0.26493056207692*y2 - 23.558171136269*y3 + 62.81368483758*y4 - 25.044375624876*y5 - 726.6773023481*y6 - 25.279634744337*y7 + 7613.977381431*y8 + 8705.584234546*y9;
    f[5] = -0.10165845665855*y + 0.369808898166*y1 + 55009.88569547*y10 - 628855.3581918*y11 + 1.7386337155617*y2 - 0.0010613983156053*y3 - 73.04044528996*y4 + 38.715902931353*y5 + 533.93236707494*y6 - 176.89674820403*y7 - 5627.792983097*y8 - 4396.5184864306*y9;
    f[6] = 0.06468842048397*y - 0.20693709388413*y1 - 31977.749169633*y10 + 377394.95668391*y11 - 1.4385610214707*y2 + 2.0803937894993*y3 + 26.684386995411*y4 - 66.11699545313*y5 - 294.0585732684*y6 + 225.66414794906*y7 + 3127.9857402144*y8 + 1252.9171216854*y9;
    f[7] = -0.027086138610538*y + 0.12165226278403*y1 + 14017.376326558*y10 - 178418.13064403*y11 + 0.6114325082337*y2 - 1.6728457425161*y3 - 10.076753202525*y4 + 22.300560522124*y5 + 80.405103351*y6 - 164.90481269069*y7 - 1296.1928115259*y8 + 38.47010441757*y9;
    f[8] = 0.007191483780127*y - 0.048290266965935*y1 - 4541.2653042532*y10 + 66377.31068023*y11 - 0.16124827091208*y2 + 0.709119167467*y3 + 2.6270158378447*y4 - 8.652734230011*y5 - 31.302316443033*y6 + 30.007366874344*y7 + 371.75140823345*y8 - 212.57543583372*y9;
    f[9] = -0.0011805267247092*y + 0.012441175044017*y1 + 1033.5152397728*y10 - 19035.038473156*y11 + 0.026440051560632*y2 - 0.18762255138411*y3 - 0.45559945511673*y4 + 2.2479829456554*y5 + 5.960965714985*y6 - 18.780519683584*y7 - 122.26158386576*y8 + 68.83121679243*y9;
    f[10] = 0.00010523722455107*y - 0.0019818599379054*y1 - 190.38081668154*y10 + 4058.237246426*y11 - 0.0023857772828689*y2 + 0.030470731773152*y3 + 0.047583738897279*y4 - 0.36804337709466*y5 - 0.7117767388128*y6 + 3.3206333452189*y7 + 11.180265720702*y8 - 65.204343679*y9;
    f[11] = -1.8271683100157e-6*y + 0.00016962052497719*y1 - 35.125255059496*y10 - 634.9168877636*y11 + 0.000047606805682165*y2 - 0.0026683340296126*y3 - 0.0019918695776913*y4 + 0.033068206962329*y5 + 0.040401344113912*y6 - 0.32364101894691*y7 - 0.7929590305146*y8 + 2.5149156268298*y9;
    f[12] = -0.0045834582651706*y - 0.009772593058002*y1 + 305.65164294284*y10 - 24432.774755377*y11 + 0.10048376103626*y2 + 0.20150666943308*y3 - 1.296867718697*y4 - 3.3278691132181*y5 + 14.024718818799*y6 + 46.407109343623*y7 - 107.89394016557*y8 - 639.7724606854*y9;
    // Photon injection
    f[number_eqs-2] -= FH_constants::gamma_N*xc*mu;
    f[number_eqs-1] += FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;
    // Heating
    if (col < 0)
        f[0] += heating->eval(z)/(-jacobian)/4.0;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

void y13_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y   = (col < 0) ? state[0]  : (col == 0) ? 1.0  : 0.0;
    double y1  = (col < 0) ? state[1]  : (col == 1) ? 1.0  : 0.0;
    double y2  = (col < 0) ? state[2]  : (col == 2) ? 1.0  : 0.0;
    double y3  = (col < 0) ? state[3]  : (col == 3) ? 1.0  : 0.0;
    double y4  = (col < 0) ? state[4]  : (col == 4) ? 1.0  : 0.0;
    double y5  = (col < 0) ? state[5]  : (col == 5) ? 1.0  : 0.0;
    double y6  = (col < 0) ? state[6]  : (col == 6) ? 1.0  : 0.0;
    double y7  = (col < 0) ? state[7]  : (col == 7) ? 1.0  : 0.0;
    double y8  = (col < 0) ? state[8]  : (col == 8) ? 1.0  : 0.0;
    double y9  = (col < 0) ? state[9]  : (col == 9) ? 1.0  : 0.0;
    double y10 = (col < 0) ? state[10] : (col == 10) ? 1.0 : 0.0;
    double y11 = (col < 0) ? state[11] : (col == 11) ? 1.0 : 0.0;
    double y12 = (col < 0) ? state[12] : (col == 12) ? 1.0 : 0.0;
    double y13 = (col < 0) ? state[13] : (col == 13) ? 1.0 : 0.0;
    double mu  = (col < 0) ? state[number_eqs-2] : (col == number_eqs-2) ? 1.0 : 0.0;
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    f[0] = 10.2583177*y + 7.17888883*y1 - 5953.7292*y10 + 15285.8225*y11 + 99364.278*y12 + 795172.34*y13 + 10.614245098*y2 + 15.72988183*y3 + 19.720864096*y4 + 9.7182377*y5 + 17.4101523*y6 + 223.756893*y7 + 378.610052*y8 - 1784.99466*y9;
    f[1] = -11.9520504*y + 9.0956934*y1 + 23632.634*y10 - 80072.797*y11 - 415937.217*y12 - 3.18015431e6*y13 + 0.49168837*y2 - 5.1990997*y3 + 0.397727907*y4 + 69.92614*y5 + 39.2949755*y6 - 843.07281*y7 - 1127.08544*y8 + 8931.4052*y9;
    f[2] = 2.19824469*y - 19.5072328*y1 - 47947.962*y10 + 207876.444*y11 + 905849.39*y12 + 6.7776376e6*y13 + 10.1103368*y2 + 14.0921528*y3 - 4.7390609*y4 - 162.747869*y5 - 35.1753412*y6 + 2000.96593*y7 + 1954.6602*y8 - 21841.7922*y9;
    f[3] = -0.48669773*y + 4.63519442*y1 + 62640.36*y10 - 345308.288*y11 - 1.28601282e6*y12 - 9.622391e6*y13 - 25.5528609*y2 - 9.9623354*y3 + 17.8165014*y4 + 248.850839*y5 - 27.7932698*y6 - 3090.47023*y7 - 1999.8985*y8 + 34602.2709*y9;
    f[4] = -0.098225908*y - 1.97890815*y1 - 57124.442*y10 + 407618.885*y11 + 1.30418498e6*y12 + 1.00047365e7*y13 + 6.5915258*y2 - 8.8974304*y3 - 17.7164265*y4 - 265.079097*y5 + 124.439957*y6 + 3422.38058*y7 + 1109.55147*y8 - 39203.5428*y9;
    f[5] = 0.133378642*y + 0.89714944*y1 + 37292.6505*y10 - 360768.539*y11 - 987815.9*y12 - 8.0196309e6*y13 - 3.41029156*y2 - 10.9011062*y3 - 6.8946368*y4 + 221.117103*y5 - 175.591199*y6 - 2845.95551*y7 + 24.9060323*y8 + 33405.5471*y9;
    f[6] = -0.083998427*y - 0.50256046*y1 - 17024.2957*y10 + 246463.175*y11 + 570403.54*y12 + 5.1166903e6*y13 + 1.82186721*y2 + 8.3745586*y3 - 15.5579442*y4 - 173.984831*y5 + 165.152392*y6 + 1835.1376*y7 - 663.0419*y8 - 21983.5886*y9;
    f[7] = 0.0471987905*y + 0.25085756*y1 + 4723.03624*y10 - 131828.16*y11 - 251735.558*y12 - 2.65095883e6*y13 - 1.01904067*y2 - 4.52468785*y3 + 11.2214832*y4 + 72.530305*y5 - 154.063199*y6 - 930.54584*y7 + 702.54165*y8 + 11317.7482*y9;
    f[8] = -0.0222569783*y - 0.092207981*y1 - 136.565246*y10 + 55342.558*y11 + 83635.604*y12 + 1.13099625e6*y13 + 0.48572233*y2 + 1.7240362*y3 - 5.8926525*y4 - 27.1189098*y5 + 63.638863*y6 + 318.336603*y7 - 461.954154*y8 - 4553.70602*y9;
    f[9] = 0.0080346732*y + 0.0237372004*y1 - 586.15255*y10 - 18072.9675*y11 - 19941.0976*y12 - 398985.135*y13 - 0.17621812*y2 - 0.466473021*y3 + 2.23606351*y4 + 7.5419391*y5 - 24.4161106*y6 - 103.916165*y7 + 152.484557*y8 + 1383.63481*y9;
    f[10] = -0.00213098343*y - 0.00409613135*y1 + 264.482466*y10 + 4462.9036*y11 + 3047.06048*y12 + 116600.733*y13 + 0.0468448408*y2 + 0.088212717*y3 - 0.61216021*y4 - 1.52855974*y5 + 6.8307293*y6 + 22.6761427*y7 - 59.041657*y8 - 373.08021*y9;
    f[11] = 0.000403963657*y + 0.000406901099*y1 - 132.101832*y10 - 857.30666*y11 - 206.776895*y12 - 27550.5988*y13 - 0.0088981117*y2 - 0.010828858*y3 + 0.119260704*y4 + 0.214669402*y5 - 1.36821758*y6 - 3.53143815*y7 + 12.7787024*y8 + 55.771599*y9;
    f[12] = -0.000050586769*y - 0.0000103032512*y1 + 13.9903355*y10 + 47.339085*y11 - 80.200183*y12 + 5116.3269*y13 + 0.00111679842*y2 + 0.00071212285*y3 - 0.0153175703*y4 - 0.0188212428*y5 + 0.180860484*y6 + 0.35979086*y7 - 1.8010419*y8 - 6.2952122*y9;
    f[13] = 3.61670602e-6*y - 2.68117242e-6*y1 - 1.33728882*y10 - 6.8602466*y11 - 48.922632*y12 - 738.84822*y13 - 0.00008012982*y2 + 3.18908315e-6*y3 + 0.00113094287*y4 + 0.00066875225*y5 - 0.0138632894*y6 - 0.0186130811*y7 + 0.148122267*y8 + 0.389101187*y9;
    f[14] = -0.00095844234*y + 0.0173162535*y1 + 1901.71286*y10 - 1020.84372*y11 - 26368.0568*y12 - 260749.442*y13 + 0.022646648*y2 - 0.266663299*y3 - 0.47528798*y4 + 3.23936729*y5 + 8.2541914*y6 - 34.1924475*y7 - 128.065474*y8 + 281.436457*y9;
    // Photon injection
    f[number_eqs-2] -= FH_constants::gamma_N*xc*mu;
    f[number_eqs-1] += FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;
    // Heating
    if (col < 0)
        f[0] += heating->eval(z)/(-jacobian)/4.0;

    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}

void y15_system::def_ODE(int, double z, double* state, double *f, int col)
{
    double y   = (col < 0) ? state[0]  : (col == 0) ? 1.0  : 0.0;
    double y1  = (col < 0) ? state[1]  : (col == 1) ? 1.0  : 0.0;
    double y2  = (col < 0) ? state[2]  : (col == 2) ? 1.0  : 0.0;
    double y3  = (col < 0) ? state[3]  : (col == 3) ? 1.0  : 0.0;
    double y4  = (col < 0) ? state[4]  : (col == 4) ? 1.0  : 0.0;
    double y5  = (col < 0) ? state[5]  : (col == 5) ? 1.0  : 0.0;
    double y6  = (col < 0) ? state[6]  : (col == 6) ? 1.0  : 0.0;
    double y7  = (col < 0) ? state[7]  : (col == 7) ? 1.0  : 0.0;
    double y8  = (col < 0) ? state[8]  : (col == 8) ? 1.0  : 0.0;
    double y9  = (col < 0) ? state[9]  : (col == 9) ? 1.0  : 0.0;
    double y10 = (col < 0) ? state[10] : (col == 10) ? 1.0 : 0.0;
    double y11 = (col < 0) ? state[11] : (col == 11) ? 1.0 : 0.0;
    double y12 = (col < 0) ? state[12] : (col == 12) ? 1.0 : 0.0;
    double y13 = (col < 0) ? state[13] : (col == 13) ? 1.0 : 0.0;
    double y14 = (col < 0) ? state[14] : (col == 14) ? 1.0 : 0.0;
    double y15 = (col < 0) ? state[15] : (col == 15) ? 1.0 : 0.0;
    double mu  = (col < 0) ? state[number_eqs-2] : (col == number_eqs-2) ? 1.0 : 0.0;
    double xc{ get_x_crit(z, cosm->ThetaCMB(z)) };
    double jacobian{ cosm->dtau_C_dz(z)*cosm->ThetaCMB(z) };

    for (int i{0}; i<number_eqs; i++)
        f[i] = 0.0;

    f[0] = 10.247096*y + 7.2598842*y1 + 6060.236*y10 + 24002.114*y11 - 52015.92*y12 - 393393.*y13 + 10.869824334*y2 + 14.55830219*y3 + 15.397257*y4 + 22.5743884*y5 + 82.12231*y6 + 111.19486*y7 - 520.3658*y8 - 1292.2474*y9 + 230698.33*y14 + 1.4568739e7*y15;
    f[1] = -11.905186*y + 8.704679*y1 - 31738.07*y10 - 104559.91*y11 + 301812.5*y12 + 1.806784e6*y13 - 0.5799576*y2 + 0.5400486*y3 + 19.022031*y4 + 5.230679*y5 - 245.98737*y6 - 243.934*y7 + 2922.031*y8 + 5520.091*y9 - 1.9419324e6*y14 - 6.823226e7*y15;
    f[2] = 2.0944789*y - 18.534232*y1 + 85215.88*y10 + 237881.92*y11 - 857243.9*y12 - 4.311512e6*y13 + 12.491867*y2 - 0.3354228*y3 - 47.13078*y4 + 2.86554*y5 + 627.0352*y6 + 412.0869*y7 - 7609.903*y8 - 11537.809*y9 + 6.562032e6*y14 + 1.674249e8*y15;
    f[3] = -0.3340751*y + 3.045117*y1 - 148881.95*y10 - 353552.2*y11 + 1.5649598e6*y12 + 6.758106e6*y13 - 29.06867*y2 + 13.808143*y3 + 81.8795*y4 - 27.894858*y5 - 1047.0854*y6 - 364.6956*y7 + 12956.223*y8 + 15369.353*y9 - 1.338502e7*y14 - 2.7229304e8*y15;
    f[4] = -0.26204205*y - 0.09292644*y1 + 187574.42*y10 + 375986.6*y11 - 2.0466035e6*y12 - 7.656251e6*y13 + 10.379812*y2 - 37.28732*y3 - 88.40848*y4 + 69.3603*y5 + 1269.5694*y6 + 58.16403*y7 - 15945.296*y8 - 13960.989*y9 + 1.8987592e7*y14 + 3.23582e8*y15;
    f[5] = 0.26818436*y - 0.8150749*y1 - 179858.4*y10 - 298559.1*y11 + 2.0294047e6*y12 + 6.584468e6*y13 - 6.540775*y2 + 15.031611*y3 + 53.00392*y4 - 87.51871*y5 - 1163.5812*y6 + 314.4158*y7 + 14954.852*y8 + 8522.898*y9 - 2.0090725e7*y14 - 2.959486e8*y15;
    f[6] = -0.17150848*y + 0.7252945*y1 + 135403.89*y10 + 179808.37*y11 - 1.5769185e6*y12 - 4.415014e6*y13 + 3.863532*y2 - 10.326346*y3 - 55.69443*y4 + 50.63798*y5 + 839.6636*y6 - 501.0359*y7 - 11005.084*y8 - 2846.15*y9 + 1.6495351e7*y14 + 2.1486086e8*y15;
    f[7] = 0.09270862*y - 0.4579761*y1 - 81472.07*y10 - 81294.74*y11 + 978955.1*y12 + 2.3370495e6*y13 - 2.0865468*y2 + 6.328252*y3 + 32.85142*y4 - 58.94584*y5 - 524.8697*y6 + 456.3017*y7 + 6473.688*y8 - 437.6717*y9 - 1.0757225e7*y14 - 1.2618671e8*y15;
    f[8] = -0.04135551*y + 0.24074137*y1 + 39531.54*y10 + 26124.363*y11 - 490369.*y12 - 977917.5*y13 + 0.9366031*y2 - 3.399675*y3 - 15.351894*y4 + 35.45715*y5 + 229.35991*y6 - 350.4528*y7 - 3082.127*y8 + 1289.7346*y9 + 5.641941e6*y14 + 6.063542e7*y15;
    f[9] = 0.01448175*y - 0.10400598*y1 - 15489.142*y10 - 4744.017*y11 + 198715.62*y12 + 319694.2*y13 - 0.3296736*y2 + 1.5093705*y3 + 5.594504*y4 - 16.783574*y5 - 84.73182*y6 + 159.39166*y7 + 1122.7468*y8 - 982.6836*y9 - 2.3912025e6*y14 - 2.3964545e7*y15;
    f[10] = -0.003866406*y + 0.0358373*y1 + 4822.611*y10 - 377.5533*y11 - 64806.56*y12 - 79301.62*y13 + 0.08860445*y2 - 0.5326368*y3 - 1.5759225*y4 + 6.176526*y5 + 24.647081*y6 - 61.77019*y7 - 351.2156*y8 + 406.1912*y9 + 816000.1*y14 + 7.800138e6*y15;
    f[11] = 0.0007639437*y - 0.009663069*y1 - 1253.6089*y10 + 550.1352*y11 + 16765.141*y12 + 13874.086*y13 - 0.017706063*y2 + 0.14661379*y3 + 0.3384129*y4 - 1.7562543*y5 - 5.572893*y6 + 18.355194*y7 + 83.36758*y8 - 151.70202*y9 - 221869.7*y14 - 2.0806496e6*y15;
    f[12] = -0.00010594227*y + 0.0019951464*y1 + 231.4677*y10 - 272.26308*y11 - 3431.01*y12 - 1455.3844*y13 + 0.0025085027*y2 - 0.03082874*y3 - 0.05393806*y4 + 0.3795697*y5 + 0.9576223*y6 - 4.123495*y7 - 15.209152*y8 + 37.33058*y9 + 46859.69*y14 + 452013.2*y15;
    f[13] = 8.709136e-6*y - 0.0003064145*y1 - 33.09186*y10 + 49.46503*y11 + 452.6927*y12 - 81.65516*y13 - 0.00021788582*y2 + 0.004817641*y3 + 0.005967876*y4 - 0.06085362*y5 - 0.11929543*y6 + 0.6854905*y7 + 2.0479108*y8 - 6.683064*y9 - 7502.512*y14 - 78304.45*y15;
    f[14] = -1.8604314e-7*y + 0.00003206978*y1 + 3.2264*y10 - 6.793299*y11 - 52.33519*y12 - 33.26619*y13 + 6.743405e-6*y2 - 0.0005123377*y3 - 0.0004025581*y4 + 0.006622404*y5 + 0.009827434*y6 - 0.07702374*y7 - 0.18660222*y8 + 0.7963814*y9 + 731.6347*y14 + 10557.13*y15;
    f[15] = -4.652504e-8*y - 1.9938095e-6*y1 - 0.17970463*y10 + 0.5621352*y11 + 3.149983*y12 - 3.899466*y13 + 8.695845e-7*y2 + 0.00003251373*y3 + 7.160866e-6*y4 - 0.0004326269*y5 - 0.0003954526*y6 + 0.005231505*y7 + 0.0092905*y8 - 0.05771648*y9 - 116.05962*y14 - 1110.8274*y15;
    f[16] = 0.0023373443*y + 0.00339986*y1 - 654.1638*y10 - 5809.532*y11 + 2084.1885*y12 + 83964.04*y13 - 0.05160936*y2 - 0.08093252*y3 + 0.6882175*y4 + 1.5226437*y5 - 7.938694*y6 - 25.278763*y7 + 80.79619*y8 + 389.9378*y9 + 80613.7*y14 - 3.078123e6*y15;

    // Photon injection
    f[number_eqs-2] -= FH_constants::gamma_N*xc*mu;
    f[number_eqs-1] += FH_constants::gamma_N/FH_constants::gamma_rho/4.0*xc*mu;

    // Heating
    if (col < 0)
        f[0] += heating->eval(z)/(-jacobian)/4.0;


    for (int i{0}; i<number_eqs; i++)
        f[i] *= jacobian;

    return;
}


//============================================================================//
// SD aniso setups
//============================================================================//

// (0): theta, mu
// (1): phi, db, vb, dm, vm, theta_ell, mu_ell
mu_limit_system::mu_limit_system(Cosmos* cosm_ptr, double k_in, int n_nu_in, int n_th_in, int n_mu_in):
FH_ODE_def{}, cosm{cosm_ptr}, k_Mpc{k_in}, kv{k_in/const_Mpc},
n_neutrino{max(n_nu_in, 4)}, n_theta{max(n_th_in, 4)}, n_mu{max(n_mu_in, 4)}
{
    eta_spl = new gsl_interp_1d{1.0e-2, 1.0e15, 2500, [&](double z){return cosm->eta(z);}};
    set_indices();

    // Initialise the ODE_def parent class
    FH_ODE_def::initialise();

    // This needs to be done better
    set_adiabatic(1.0e9);

    num_jac = 1;
}

void mu_limit_system::set_indices()
{
    index_phi = 0;
    index_delta_dm = 1;
    index_v_dm = 2;
    index_delta_b = 3;
    index_v_b = 4;
    index_neutrino = 5;
    index_theta = index_neutrino + n_neutrino;
    index_mu = index_theta + n_theta;
    index_theta_bg = index_mu + n_mu;
    index_mu_bg = index_theta_bg + 1;


    FH_ODE_def::set_neq(5 + n_neutrino + n_theta + n_mu + 2);
}

void mu_limit_system::set_adiabatic(double z)
{
    // Ma & Bertschinger -> C = 0.5
    double ktau = kv*eta_spl->evaluate(z);
    double R_Nu = cosm->R_Nu(z);
    double psi = 10.0/(15.0+4.0*R_Nu);
    double delta_g = -2.0*psi;
    double theta_c = 1.0/2.0*ktau*psi;
    double A_zeta = 1.0e-4;

    for (int i{0}; i<number_eqs; ++i)
        _state.y[i] = 0.0;

    // phi
    _state.y[index_phi] = -(1.0+2.0/5.0*R_Nu)*psi*A_zeta;
    // delta_dm
    _state.y[index_delta_dm] = 3.0/4.0*delta_g*A_zeta;
    // v_dm
    _state.y[index_v_dm] = theta_c*A_zeta;
    // delta_b
    _state.y[index_delta_b] = 3.0/4.0*delta_g*A_zeta;
    // v_b
    _state.y[index_v_b] = theta_c*A_zeta;

    // neutrino_0
    _state.y[index_neutrino+0] += delta_g/4.0*A_zeta;
    // neutrino_1
    _state.y[index_neutrino+1] += theta_c/3.0*A_zeta;
    // neutrino_2
    _state.y[index_neutrino+2] += ktau*theta_c/15.0*A_zeta;

    // theta_0
    _state.y[index_theta+0] = delta_g/4.0*A_zeta;
    // theta_1
    _state.y[index_theta+1] = theta_c/3.0*A_zeta;
}

vector<string> mu_limit_system::get_state_header() const
{
    vector<string> rval{"z", "phi", "delta_dm", "v_dm", "delta_b", "v_b"};

    for (int ell{0}; ell<n_neutrino; ++ell)
        rval.push_back( "neutrino_" + to_string(ell) );

    for (int ell{0}; ell<n_theta; ++ell)
        rval.push_back( "theta_" + to_string(ell) );

    for (int ell{0}; ell<n_mu; ++ell)
        rval.push_back( "mu_" + to_string(ell) );

    rval.push_back("theta_bg");
    rval.push_back("mu_bg");

    return rval;
}

void mu_limit_system::algebraic_update(double z, double* state)
{
    if(background.zv == z)
        return;

    background.zv = z;
    background.Hz = cosm->H(z);
    background.a = 1.0/(1.0+z);
    background.Hc = background.a*background.Hz/const_cl;
    background.kappa = FOURPI*const_G*pow(background.a/const_cl, 2.0);
    background.R = cosm->R_bg(z);
    background.dtau_deta = -cosm->dtau_deta(z);
    background.sig_s2 = pow(cosm->c_sb(z), 2.0);
    background.eta = eta_spl->evaluate(z);
    background.deta_dz = cosm->deta_dz(z);
    background.dysc_deta = cosm->dtau_deta(z)*cosm->ThetaCMB(z);

    background.rho_dm = cosm->rho_dm(z);
    background.rho_b = cosm->rho_baryon(z);
    background.rho_g = cosm->rho_gamma(z);
    background.rho_Nu = cosm->rho_Nu(z);

    background.TCMB = cosm->TCMB(z);
    background.NH = cosm->NH(z);

    double phi      = state[index_phi];
    double delta_dm = state[index_delta_dm];
    double delta_b  = state[index_delta_b];
    double neut_0   = state[index_neutrino+0];
    double neut_2   = state[index_neutrino+2];
    double theta_0  = state[index_theta+0];
    double theta_2  = state[index_theta+2];

    background.del_rho_m0 = background.rho_dm*delta_dm + background.rho_b*delta_b;
    background.del_rho_r0 = background.rho_g*theta_0 + background.rho_Nu*neut_0;
    background.del_rho_r2 = background.rho_g*theta_2 + background.rho_Nu*neut_2;

    background.psi = -8.0*background.kappa/kv/kv*background.del_rho_r2 - phi;
    background.xc = get_x_crit(z, cosm->ThetaCMB(z));
}

void mu_limit_system::def_ODE(int neq, double z, double* state, double *f, int col)
{
    algebraic_update(z, state);

    for (int i{0}; i<number_eqs; ++i)
        f[i] = 0.0;

    if (col < 0 || num_jac == 1)
    {
        def_ODE_full(neq, z, state, f, col);
    } else {
        def_ODE_jac(neq, z, state, f, col);
    }

    for (int i{0}; i<number_eqs; ++i)
        f[i] *= background.deta_dz;
}

void mu_limit_system::def_ODE_full(int, double z, double* state, double *f, int col)
{
    double Phi = state[index_phi];
    //double delta_dm = state[index_delta_dm];
    double vt_dm = state[index_v_dm];
    double delta_b = state[index_delta_b];
    double vt_b = state[index_v_b];

    double Nu0 = state[index_neutrino+0];
    double Nu1 = state[index_neutrino+1];
    double Nu2 = state[index_neutrino+2];

    double Theta0 = state[index_theta+0];
    double Theta1 = state[index_theta+1];
    double Theta2 = state[index_theta+2];

    double mu_0 = state[index_mu+0];
    double mu_1 = state[index_mu+1];
    double mu_2 = state[index_mu+2];

    double mu_bg = state[index_mu_bg];

    f[index_phi] = background.kappa*(background.del_rho_m0+4.0*background.del_rho_r0)-kv*kv*Phi;
    f[index_phi] /= 3.0*background.Hc;
    f[index_phi] += background.Hc*background.psi;

    f[index_delta_dm] = -3.0*f[index_phi] - kv*vt_dm;
    f[index_v_dm] = kv*background.psi-background.Hc*vt_dm;

    f[index_delta_b] = -3.0*f[index_phi] - kv*vt_b;
    f[index_v_b] = kv*background.psi-background.Hc*vt_b+kv*background.sig_s2*delta_b+background.dtau_deta/background.R*(vt_b-3.0*Theta1);

    f[index_neutrino+0] = -f[index_phi] - kv*Nu1;
    f[index_neutrino+1] = kv*(background.psi+Nu0-2.0*Nu2)/3.0;

    int l;
    for(l=2; l<n_neutrino-1; l++)
        f[index_neutrino+l] = kv/(2.0+1.0/l)*(state[index_neutrino+l-1]-(1.0+1.0/l)*state[index_neutrino+l+1]);

    double Nulmaxp1 = (2.0*l+1.0)/kv/background.eta*state[index_neutrino+l]-state[index_neutrino+l-1];
    f[index_neutrino+l] = kv/(2.0+1.0/l)*(state[index_neutrino+l-1]-(1.0+1.0/l)*Nulmaxp1);

    f[index_theta+0] = -f[index_phi] - kv*Theta1;
    f[index_theta+0] -= FH_constants::gamma_T*background.xc*(mu_0 + (delta_b + Theta0/2.0)*mu_bg)*background.dysc_deta;

    f[index_theta+1] = kv*(background.psi+Theta0-2.0*Theta2)/3.0+background.dtau_deta*(Theta1-vt_b/3.0);
    f[index_theta+2] = 0.4*kv*(Theta1-1.5*state[index_theta+3]) + 0.9*background.dtau_deta*Theta2;

    for(l=3; l<n_theta-1; l++)
    {
        f[index_theta+l] = kv/(2.0+1.0/l)*(state[index_theta+l-1]-(1.0+1.0/l)*state[index_theta+l+1]);
        f[index_theta+l] += background.dtau_deta*state[index_theta+l];
    }

    f[index_theta+l] = kv*state[index_theta+l-1]-( (1.0+l)/background.eta-background.dtau_deta )*state[index_theta+l];

    // mu_0
    f[index_mu+0] += FH_constants::gamma_N*background.xc*(mu_0 + (delta_b + Theta0/2.0)*mu_bg)*background.dysc_deta;
    f[index_mu+0] -= kv*mu_1 - 4.0*mu_bg*f[index_phi];
    // mu_1
    f[index_mu+1] = kv/3.0*mu_0 - 2.0/3.0*kv*mu_2 + 4.0*mu_bg*kv/3.0*background.psi + background.dtau_deta*(mu_1 - 4.0*mu_bg*vt_b/3.0);
    // mu_2
    f[index_mu+2] = 2.0/5.0*kv*mu_1 - 3.0/5.0*kv*state[index_mu+3] + 9.0/10.0*background.dtau_deta*mu_2;
    // mu_ell
    for (l=3; l<n_mu-1; l++)
    {
        f[index_mu+l] = kv/(2.0 + 1.0/l)*(state[index_mu+l-1]-(1.0+1.0/l)*state[index_mu+l+1]);
        f[index_mu+l] += background.dtau_deta*state[index_mu+l];
    }
    //f[index_mu+l] = kv/(2.0 + 1.0/l)*state[index_mu+l-1] + background.dtau_deta*state[index_mu+l];
    f[index_mu+l] = kv*state[index_mu+l-1]-( (1.0+l)/background.eta - background.dtau_deta )*state[index_mu+l];

    // theta_bg
    f[index_theta_bg] = FH_constants::gamma_T*background.dysc_deta*background.xc*mu_bg;
    // mu_bg
    f[index_mu_bg] = -FH_constants::gamma_N*background.dysc_deta*background.xc*mu_bg + FH_constants::gamma_rho*16.0*heater->eval(z)/4.0/(-background.deta_dz);

    return;
}

void mu_limit_system::def_ODE_jac(int, double z, double* state, double *f, int col)
{
    //throw_error("mu_limit_system::def_ODE_jac", "This function isn't yet working!", 1);
    double mu_bg    = state[index_mu_bg];
    double phi      = state[index_phi];
    double delta_b  = state[index_delta_b];
    double v_b      = state[index_v_b];
    double theta_0  = state[index_theta+0];

    if(col==index_phi)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[index_phi]=-kv*kv;
        f[index_phi]/=3.0*background.Hc;
        f[index_phi]+=-background.Hc;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[index_delta_dm]=-3.0*f[index_phi];
        f[index_v_dm]=-kv;

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b]=-3.0*f[index_phi];
        f[index_v_b]=-kv;

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_neutrino+0]=-f[index_phi];
        f[index_neutrino+1]=-kv/3.0;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-f[index_phi];
        f[index_theta+1]=-kv/3.0;

        // d mu_0 / d phi
        f[index_mu+0] = -4.0*mu_bg*f[index_phi];
        // d mu_1 / d phi
        f[index_mu+1] = -4.0*mu_bg*kv/3.0;
    }
    else if(col==index_delta_dm)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[index_phi]=background.kappa*background.rho_dm;
        f[index_phi]/=3.0*background.Hc;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[index_delta_dm]=-3.0*f[index_phi];

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b]=-3.0*f[index_phi];

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_neutrino+0]=-f[index_phi];

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-f[index_phi];

        // d mu_0 / d delta_dm
        f[index_mu+0] = -4.0*mu_bg*f[index_phi];
    }
    else if(col==index_v_dm)
    {
        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[index_delta_dm]=-kv;
        f[index_v_dm]=-background.Hc;
    }
    else if(col==index_delta_b)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[index_phi]=background.kappa*background.rho_b;
        f[index_phi]/=3.0*background.Hc;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[index_delta_dm]=-3.0*f[index_phi];

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b]=-3.0*f[index_phi];
        f[index_v_b]=kv*background.sig_s2;

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_neutrino+0]=-f[index_phi];

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-f[index_phi];

        f[index_mu+0] = -4.0*mu_bg*f[index_phi] + background.dysc_deta*FH_constants::gamma_N*background.xc*mu_bg;
    }
    else if(col==index_v_b)
    {
        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b] = -kv;
        f[index_v_b] = -background.Hc+background.dtau_deta/background.R;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+1] = -background.dtau_deta/3.0;

        // d mu_1 / d v_b
        f[index_mu+1] = -4.0*mu_bg*background.dtau_deta/3.0;
    }
    else if(col==index_neutrino+0)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[index_phi]=background.kappa*4.0*background.rho_Nu;
        f[index_phi]/=3.0*background.Hc;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[index_delta_dm]=-3.0*f[index_phi];

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b]=-3.0*f[index_phi];

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_neutrino+0]=-f[index_phi];
        f[index_neutrino+1]=kv/3.0;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-f[index_phi];
    }
    else if(col==index_neutrino+1)
    {
        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_neutrino+0]=-kv;
        f[index_neutrino+2]=0.4*kv;
    }
    else if(col==index_neutrino+2)
    {
        double Psi=-8.0*background.kappa/kv/kv*background.rho_Nu;

        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[index_phi]+=background.Hc*Psi;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[index_delta_dm]=-3.0*f[index_phi];
        f[index_v_dm]=kv*Psi;

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b]=-3.0*f[index_phi];
        f[index_v_b]=kv*Psi;

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_neutrino+0]=-f[index_phi];
        f[index_neutrino+1]=kv*(Psi-2.0)/3.0;

        if(index_neutrino+3<index_theta)
            f[index_neutrino+3] =kv/(2.0+1.0/3.0);

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-f[index_phi];
        f[index_theta+1]=kv*Psi/3.0;
    }
    else if(col>index_neutrino+2 && col<index_theta)
    {
        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        int l=col-index_neutrino-1;
        f[index_neutrino+l] =-(1.0+1.0/l)*kv/(2.0+1.0/l);

        l=col-index_neutrino+1;
        if(index_neutrino+l<index_theta) f[index_neutrino+l]=kv/(2.0+1.0/l);

        if(col+1==index_theta) f[col]=-(1.0+l)/background.eta;
        if(col+2==index_theta) f[col+1]=kv;
    }
    else if(col==index_theta)
    {
        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[index_phi]=background.kappa*4.0*background.rho_g;
        f[index_phi]/=3.0*background.Hc;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[index_delta_dm]=-3.0*f[index_phi];

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b]=-3.0*f[index_phi];

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_neutrino+0]=-f[index_phi];

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-f[index_phi];
        f[index_theta+1]=kv/3.0;

        // d mu_0 / d theta_0
        f[index_mu+0] = -4.0*mu_bg*f[index_phi] + background.dysc_deta*FH_constants::gamma_N*background.xc/2.0*mu_bg;
        // d mu_1 / d theta_0
        f[index_mu+1] = 4.0*mu_bg*kv/3.0;
    }
    else if(col==index_theta+1)
    {
        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_v_b]=-3.0*background.dtau_deta/background.R;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-kv;
        f[index_theta+1]=background.dtau_deta;
        f[index_theta+2]=0.4*kv;
    }
    else if(col==index_theta+2)
    {
        double Psi=-8.0*background.kappa/kv/kv*background.rho_g;

        //==========================================================================================
        // potential Phi (after this step f[0] is still derivative with respect to conformal time)
        //==========================================================================================
        f[index_phi]+=background.Hc*Psi;

        //==========================================================================================
        // dark matter density and velocity (velocities are in units of c)
        //==========================================================================================
        f[index_delta_dm]=-3.0*f[index_phi];
        f[index_v_dm]=kv*Psi;

        //==========================================================================================
        // baryon density and velocity
        //==========================================================================================
        f[index_delta_b]=-3.0*f[index_phi];
        f[index_v_b]=kv*Psi;

        //==========================================================================================
        // Neutrino moments (massless)
        //==========================================================================================
        f[index_neutrino+0]=-f[index_phi];
        f[index_neutrino+1]=kv*Psi/3.0;

        //==========================================================================================
        // Photon moments
        //==========================================================================================
        f[index_theta+0]=-f[index_phi];
        f[index_theta+1]=kv*(Psi-2.0)/3.0;
        f[index_theta+2]=0.9*background.dtau_deta;

        f[index_theta+3] =kv/(2.0+1.0/3.0);

        // d mu_0 / d theta_2
        f[index_mu+0] = -4.0*mu_bg*f[index_phi];
        // d mu_1 / d theta_2
        f[index_mu+1] = 4.0*mu_bg*kv*Psi/3.0;
    }
    else if(col>index_theta+2 && col<index_mu)
    {
        //==========================================================================================
        // Photon moments
        //==========================================================================================
        int l=col-index_theta-1;
        f[index_theta+l] =-(1.0+1.0/l)*kv/(2.0+1.0/l);

        l=col-index_theta;
        f[index_theta+l]+=background.dtau_deta;

        l=col-index_theta+1;
        if(index_theta+l<index_mu) f[index_theta+l] =kv/(2.0+1.0/l);

        if(col+1==index_mu) f[col]=-(1.0+l)/background.eta+background.dtau_deta;
        if(col+2==index_mu) f[col+1]=kv;
    }
    // mu_0
    else if(col == index_mu)
    {
        // d theta_0 / d mu_0
        f[index_theta+0] = -background.dysc_deta*FH_constants::gamma_T*background.xc;
        // d mu_0 / d mu_0
        f[index_mu+0] = background.dysc_deta*FH_constants::gamma_N*background.xc;
        // d mu_1 / d mu_0
        f[index_mu+1] = kv/3.0;
    }
    // mu_1
    else if(col == index_mu+1)
    {
        // d mu_0 / d mu_1
        f[index_mu+0] = -kv;
        // d mu_1 / d mu_1
        f[index_mu+1] = background.dtau_deta;
        // d mu_2 / d mu_1
        f[index_mu+2] = 2.0/5.0*kv;
    }
    // mu_2
    else if(col == index_mu+2)
    {
        // d mu_1 / d mu_2
        f[index_mu+1] = -2.0/3.0*kv;
        // d mu_2 / d mu_2
        f[index_mu+2] = 9.0/10.0*background.dtau_deta;
        // d mu_3 / d mu_2
        f[index_mu+3] = kv/(2.0+1.0/3.0);
    }
    // mu_ell
    else if(col>index_mu+2 && col<index_theta_bg)
    {
        int l = col-index_mu-1;
        f[index_mu+l] = -(1.0+1.0/l)*kv/(2.0+1.0/l);

        l = col-index_mu;
        f[index_mu+l] += background.dtau_deta;

        l = col-index_mu+1;
        if (index_mu+l<index_theta_bg)
            f[index_mu+l] = kv/(2.0+1.0/l);

        if(col+1 == index_theta_bg) f[col] =- (1.0+l)/background.eta+background.dtau_deta;
        if(col+2 == index_theta_bg) f[col+1] = kv;
    }
    else if(col==index_mu_bg)
    {
        double phi_prime = (background.kappa*(background.del_rho_m0+4.0*background.del_rho_r0)-kv*kv*phi)/3.0/background.Hc + background.Hc*background.psi;

        // d theta_bg / d mu_bg
        f[index_theta_bg] = background.dysc_deta*FH_constants::gamma_T*background.xc;
        // d mu_bg / d mu_bg
        f[index_mu_bg] = -background.dysc_deta*FH_constants::gamma_N*background.xc;

        // d theta_0 / d mu_bg
        f[index_theta+0] = - background.dysc_deta*FH_constants::gamma_T*background.xc*(delta_b + theta_0/2.0);
        // d mu_0 / d mu_bg
        f[index_mu+0] = - 4.0*phi_prime + background.dysc_deta*FH_constants::gamma_N*background.xc*(delta_b + theta_0/2.0);
        // d mu_1 / d mu_bg
        f[index_mu+1] = + 4.0*kv/3.0*background.psi - background.dtau_deta*4.0*v_b/3.0;

    }

    return;
}
