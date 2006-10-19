/*
   Program isotopes
   Derived from Alan L. Rockwood's mercury6.c
   Anal. Chem. 68(13) 2027-2030 (1997)
   original programs and data zipped in mercury.zip                    
   
   changed by Wybo H. Dekker to run entirely from the command line:    
   Usage:
           isotopes molecular_formula [charge]
                                                                       
   Standard output can be fed to xyplot for plotting
   
   MERCURY6 is a version of MERCURY5 that omitts outputing flanking    
   zeros in the ouput file.                                            
   MERCURY5 is a version of MERCURY2 using (mostly) double percision.  
   instead of floating point arithmatic. It gives more accurate        
   intensity values than MERCURY2.                                     
   MERCURY2 is an integer based version of MERCURY, although most of   
   the arithmetic is floating point. Using integer (changed to float)  
   values for isotopic masses, the calculation can be performed with   
   a much smaller data set and is extremely fast.  The ASCII output    
   file is a stick representation of the mass spectrum. There is no    
   ultrahigh resolution mode in this program.                          
                                                                       
   Algorithm by       Alan L. Rockwood                                 
   Programming by     Steve Van Orden                                  
*/
 
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <malloc.h>
#include <ctype.h>
#include <string.h>
 
#define PI      3.1415926535897932384626433832795028841968
#define TWOPI   6.2831853071795864769252867665590057683936
#define HALFPI  1.5707963267948966192313216916397514420984
#define ProtonMass   1.00727649
#define ElectronMass 0.00054858
#define MAXAtomNo    103		/* allows for elements H - Lr */
#define MAXIsotopes  20			/* allows for 20 elements in molecular formula */
#define EZS Element[Z].Symbol
#define EZNI Element[Z].NumIsotopes
#define EZM Element[Z].IsoMass
#define EZI Element[Z].IntMass
#define EZP Element[Z].IsoProb
#define EZW Element[Z].WrapMass
#define EZNA Element[Z].NumAtoms
 
struct
{
   char  Symbol[3];	/* Elemental symbol */
   int	 NumIsotopes;	/* Number of stable isotopes */
   float IsoMass[10];	/* Array of isotopic masses */
   int   IntMass[10];	/* Array of integer isotopic masses */
   float IsoProb[10];	/* Array of isotopic probabilities */
   int   WrapMass[10];	/* Array of wrap-around masses */
   long  NumAtoms;	/* Number of occurances of element in molecular formula */
 
} Element[MAXAtomNo+1]=	/* 104 elements allows for Z=103 or Lr */
{ {},
  {"H",	2,
	{1.007825,2.014102},
	{1,2},
	{0.999850,0.000150}},
  {"He",	2,
	{3.016030,4.002600},
	{3,4},
	{0.000001,0.999999}},
  {"Li",	2,
	{6.015121,7.016003},
	{6,7},
	{0.075000,0.925000}},
  {"Be",	1,
	{9.012182},
	{9},
	{1.000000}},
  {"B",	2,
	{10.012937,11.009305},
	{10,11},
	{0.199000,0.801000}},
  {"C",	2,
	{12.000000,13.003355},
	{12,13},
	{0.988930,0.011070}},
  {"N",	2,
	{14.003073,15.000109},
	{14,15},
	{0.996337,0.003663}},
  {"O",	3,
	{15.994914,16.999132,17.999161},
	{16,17,18},
	{0.997590,0.000374,0.002036}},
  {"F",	1,
	{18.998404},
	{19},
	{1.000000}},
  {"Ne",	3,
	{19.992435,20.993843,21.991383},
	{20,21,22},
	{0.904800,0.002700,0.092500}},
  {"Na",	1,
	{22.989767},
	{23},
	{1.000000}},
  {"Mg",	3,
	{23.985043,24.985838,25.982594},
	{24,25,26},
	{0.789900,0.100000,0.110100}},
  {"Al",	1,
	{26.981539},
	{27},
	{1.000000}},
  {"Si",	3,
	{27.976927,28.976496,29.973770},
	{28,29,30},
	{0.922300,0.046700,0.031000}},
  {"P",	1,
	{30.973763},
	{31},
	{1.000000}},
  {"S",	4,
	{31.972071,32.971455,33.967865,35.967079},
	{32,33,34,36},
	{0.950200,0.007500,0.042100,0.000200}},
  {"Cl",	2,
	{34.968853,36.965904},
	{35,37},
	{0.755290,0.244710}},
  {"Ar",	3,
	{35.967545,37.962730,39.962383},
	{36,38,40},
	{0.003370,0.000630,0.996000}},
  {"K",	3,
	{38.963707,39.964001,40.961826},
	{39,40,41},
	{0.932581,0.000117,0.067302}},
  {"Ca",	6,
	{39.962589,41.958618,42.958767,43.955479,45.953690,47.952534},
	{40,42,43,44,46,48},
	{0.969410,0.006470,0.001350,0.020860,0.000040,0.001870}},
  {"Sc",	1,
	{44.955910},
	{45},
	{1.000000}},
  {"Ti",	5,
	{45.952629,46.951763,47.947948,48.947872,49.944794},
	{46,47,48,49,50},
	{0.080000,0.073000,0.738000,0.055000,0.054000}},
  {"V",	2,
	{49.947163,50.943962},
	{50,51},
	{0.002500,0.997500}},
  {"Cr",	4,
	{49.946045,51.940510,52.940651,53.938881},
	{50,52,53,54},
	{0.043450,0.837900,0.095000,0.023650}},
  {"Mn",	1,
	{54.938046},
	{55},
	{1.000000}},
  {"Fe",	4,
	{53.939613,55.934940,56.935394,57.933277},
	{54,56,57,58},
	{0.059000,0.917200,0.021000,0.002800}},
  {"Co",	1,
	{58.933197},
	{59},
	{1.000000}},
  {"Ni",	5,
	{57.935345,59.930786,60.931057,61.928345,63.927967},
	{58,60,61,62,64},
	{0.682700,0.261000,0.011300,0.035900,0.009100}},
  {"Cu",	2,
	{62.939598,64.927795},
	{63,65},
	{0.691700,0.308300}},
  {"Zn",	5,
	{63.929146,65.926033,66.927132,67.924843,69.925323},
	{64,66,67,68,70},
	{0.486000,0.279000,0.041000,0.188000,0.006000}},
  {"Ga",	2,
	{68.925583,70.924698},
	{69,71},
	{0.601080,0.398920}},
  {"Ge",	5,
	{69.924248,71.922081,72.923462,73.921181,75.921402},
	{70,72,73,74,76},
	{0.205000,0.274000,0.078000,0.365000,0.078000}},
  {"As",	1,
	{74.921593},
	{75},
	{1.000000}},
  {"Se",	6,
	{73.922478,75.919212,76.919914,77.918999,79.916519,81.916695},
	{74,76,77,78,80,82},
	{0.009000,0.091000,0.076000,0.236000,0.499000,0.089000}},
  {"Br",	2,
	{78.918335,80.916290},
	{79,81},
	{0.506900,0.493100}},
  {"Kr",	6,
	{77.914001,79.916382,81.913483,82.914139,83.911507,85.910614},
	{78,80,82,83,84,86},
	{0.003500,0.022500,0.116000,0.115000,0.570000,0.173000}},
  {"Rb",	2,
	{84.911797,86.909187},
	{85,87},
	{0.721700,0.278300}},
  {"Sr",	4,
	{83.913429,85.909264,86.908882,87.905617},
	{84,86,87,88},
	{0.005600,0.098600,0.070000,0.825800}},
  {"Y",	1,
	{88.905846},
	{89},
	{1.000000}},
  {"Zr",	5,
	{89.904701,90.905647,91.905037,93.906311,95.908272},
	{90,91,92,94,96},
	{0.514500,0.112200,0.171500,0.173800,0.028000}},
  {"Nb",	1,
	{92.906380},
	{93},
	{1.000000}},
  {"Mo",	7,
	{91.906807,93.905083,94.905838,95.904678,96.906021,97.905403,99.907478},
	{92,94,95,96,97,98,100},
	{0.148400,0.092500,0.159200,0.166800,0.095500,0.241300,0.096300}},
  {"Tc",	1,
	{98.000000},
	{98},
	{1.000000}},
  {"Ru",	7,
	{95.907600,97.905289,98.905937,99.904221,100.905579,101.904350,103.905426},
	{96,98,99,100,101,102,104},
	{0.055400,0.018600,0.127000,0.126000,0.171000,0.316000,0.186000}},
  {"Rh",	1,
	{102.905502},
	{103},
	{1.000000}},
  {"Pd",	6,
	{101.905632,103.904030,104.905083,105.903481,107.903893,109.905167},
	{102,104,105,106,108,110},
	{0.010200,0.111400,0.223300,0.273300,0.264600,0.117200}},
  {"Ag",	2,
	{106.905090,108.904755},
	{107,109},
	{0.518390,0.481610}},
  {"Cd",	8,
	{105.906464,107.904175,109.903008,110.904182,111.902756,112.904404,113.903358,115.904755},
	{106,108,110,111,112,113,114,116},
	{0.012500,0.008900,0.124900,0.128000,0.241300,0.122200,0.287300,0.074900}},
  {"In",	2,
	{112.904060,114.903877},
	{113,115},
	{0.043000,0.957000}},
  {"Sn",	10,
	{111.904823,113.902786,114.903351,115.901749,116.902954,117.901611,118.903313,119.902199,121.903442,123.905273},
	{112,114,115,116,117,118,119,120,122,124},
	{0.009700,0.006500,0.003600,0.145300,0.076800,0.242200,0.085800,0.325900,0.046300,0.057900}},
  {"Sb",	2,
	{120.903824,122.904213},
	{121,123},
	{0.574000,0.426000}},
  {"Te",	8,
	{119.904045,121.903053,122.904274,123.902824,124.904434,125.903313,127.904465,129.906235},
	{120,122,123,124,125,126,128,130},
	{0.000950,0.025900,0.009050,0.047900,0.071200,0.189300,0.317000,0.338700}},
  {"I",	1,
	{126.904472},
	{127},
	{1.000000}},
  {"Xe",	9,
	{123.905891,125.904282,127.903534,128.904785,129.903503,130.905075,131.904144,133.905396,135.907211},
	{124,126,128,129,130,131,132,134,136},
	{0.001000,0.000900,0.019100,0.264000,0.041000,0.212000,0.269000,0.104000,0.089000}},
  {"Cs",	1,
	{132.905426},
	{133},
	{1.000000}},
  {"Ba",	7,
	{129.906281,131.905045,133.904480,134.905670,135.904556,136.905807,137.905228},
	{130,132,134,135,136,137,138},
	{0.001060,0.001010,0.024200,0.065930,0.078500,0.112300,0.717000}},
  {"La",	2,
	{137.907104,138.906342},
	{138,139},
	{0.000900,0.999100}},
  {"Ce",	4,
	{135.907135,137.905991,139.905426,141.909241},
	{136,138,140,142},
	{0.001900,0.002500,0.884300,0.111300}},
  {"Pr",	1,
	{140.907654},
	{141},
	{1.000000}},
  {"Nd",	7,
	{141.907715,142.909805,143.910080,144.912567,145.913116,147.916885,149.920883},
	{142,143,144,145,146,148,150},
	{0.271300,0.121800,0.238000,0.083000,0.171900,0.057600,0.056400}},
  {"Pm",	1,
	{145.000000},
	{145},
	{1.000000}},
  {"Sm",	7,
	{143.912003,146.914902,147.914825,148.917175,149.917267,151.919724,153.922211},
	{144,147,148,149,150,152,154},
	{0.031000,0.150000,0.113000,0.138000,0.074000,0.267000,0.227000}},
  {"Eu",	2,
	{150.919846,152.921219},
	{151,153},
	{0.478000,0.522000}},
  {"Gd",	7,
	{151.919785,153.920868,154.922623,155.922119,156.923950,157.924103,159.927048},
	{152,154,155,156,157,158,160},
	{0.002000,0.021800,0.148000,0.204700,0.156500,0.248400,0.218600}},
  {"Tb",	1,
	{158.925339},
	{159},
	{1.000000}},
  {"Dy",	7,
	{155.925278,157.924408,159.925186,160.926926,161.926788,162.928726,163.929169},
	{156,158,160,161,162,163,164},
	{0.000600,0.001000,0.023400,0.189000,0.255000,0.249000,0.282000}},
  {"Ho",	1,
	{164.930313},
	{165},
	{1.000000}},
  {"Er",	6,
	{161.928772,163.929199,165.930283,166.932053,167.932373,169.935455},
	{162,164,166,167,168,170},
	{0.001400,0.016100,0.336000,0.229500,0.268000,0.149000}},
  {"Tm",	1,
	{168.934219},
	{169},
	{1.000000}},
  {"Yb",	7,
	{167.933899,169.934753,170.936325,171.936371,172.938202,173.938858,175.942566},
	{168,170,171,172,173,174,176},
	{0.001300,0.030500,0.143000,0.219000,0.161200,0.318000,0.127000}},
  {"Lu",	2,
	{174.940765,175.942673},
	{175,176},
	{0.974100,0.025900}},
  {"Hf",	6,
	{173.940048,175.941406,176.943222,177.943695,178.945816,179.946548},
	{174,176,177,178,179,180},
	{0.001620,0.052060,0.186060,0.272970,0.136290,0.351000}},
  {"Ta",	2,
	{179.947464,180.947998},
	{180,181},
	{0.000120,0.999880}},
  {"W",	5,
	{179.946701,181.948196,182.950226,183.950928,185.954361},
	{180,182,183,184,186},
	{0.001200,0.263000,0.142800,0.307000,0.286000}},
  {"Re",	2,
	{184.952957,186.955750},
	{185,187},
	{0.374000,0.626000}},
  {"Os",	7,
	{183.952484,185.953827,186.955734,187.955856,188.958130,189.958435,191.961472},
	{184,186,187,188,189,190,192},
	{0.000200,0.015800,0.016000,0.133000,0.161000,0.264000,0.410000}},
  {"Ir",	2,
	{190.960587,192.962921},
	{191,193},
	{0.373000,0.627000}},
  {"Pt",	6,
	{189.959915,191.961014,193.962662,194.964767,195.964920,197.967865},
	{190,192,194,195,196,198},
	{0.000100,0.007900,0.329000,0.338000,0.253000,0.072000}},
  {"Au",	1,
	{196.966537},
	{197},
	{1.000000}},
  {"Hg",	7,
	{195.965805,197.966736,198.968246,199.968307,200.970276,201.970612,203.973465},
	{196,198,199,200,201,202,204},
	{0.001500,0.100000,0.169000,0.231000,0.132000,0.298000,0.068500}},
  {"Tl",	2,
	{202.972321,204.974396},
	{203,205},
	{0.295240,0.704760}},
  {"Pb",	4,
	{203.973022,205.974442,206.975876,207.976624},
	{204,206,207,208},
	{0.014000,0.241000,0.221000,0.524000}},
  {"Bi",	1,
	{208.980377},
	{209},
	{1.000000}},
  {"Po",	1,
	{209.000000},
	{209},
	{1.000000}},
  {"At",	1,
	{210.000000},
	{210},
	{1.000000}},
  {"Rn",	1,
	{222.000000},
	{222},
	{1.000000}},
  {"Fr",	1,
	{223.000000},
	{223},
	{1.000000}},
  {"Ra",	1,
	{226.024994},
	{226},
	{1.000000}},
  {"Ac",	1,
	{227.028000},
	{227},
	{1.000000}},
  {"Th",	1,
	{232.038055},
	{232},
	{1.000000}},
  {"Pa",	1,
	{231.035904},
	{231},
	{1.000000}},
  {"U",	3,
	{234.040939,235.043930,238.050781},
	{234,235,238},
	{0.000055,0.007200,0.992745}},
  {"Np",	1,
	{237.048004},
	{237},
	{1.000000}},
  {"Pu",	1,
	{244.000000},
	{244},
	{1.000000}},
  {"Am",	1,
	{243.000000},
	{243},
	{1.000000}},
  {"Cm",	1,
	{247.000000},
	{247},
	{1.000000}},
  {"Bk",	1,
	{247.000000},
	{247},
	{1.000000}},
  {"Cf",	1,
	{251.000000},
	{251},
	{1.000000}},
  {"Es",	1,
	{252.000000},
	{252},
	{1.000000}},
  {"Fm",	1,
	{257.000000},
	{257},
	{1.000000}},
  {"Md",	1,
	{258.000000},
	{258},
	{1.000000}},
  {"No",	1,
	{259.000000},
	{259},
	{1.000000}},
  {"Lr",	1,
	{260.000000},
	{260},
	{1.000000}}
};
int	AtomicNum[MAXIsotopes];	/* Atomic numbers of elements parsed from molecular formula */
  
/*************************************************/
/* FUNCTION CalcVariances - called by main()     */
/*************************************************/
void
CalcVariances(double *MolVar, double *IntMolVar, int NumElements)
{
   int i, j, Z;
   double Var, IntVar;
   double avemass, intavemass;
 
   *MolVar = *IntMolVar = 0;
   for (i=0; i<NumElements; i++)
   {
      Z = AtomicNum[i];
      avemass = intavemass = 0;
      for (j=0; j<EZNI; j++)
      {
	 avemass += EZM[j] * EZP[j];
	 intavemass += EZI[j] * EZP[j];
      }
      Var = IntVar = 0;
      for (j=0; j<EZNI; j++)
      {
	 Var += (EZM[j] - avemass) * (EZM[j] - avemass) * EZP[j];
	 IntVar += (EZI[j] - intavemass) * (EZI[j] - intavemass) * EZP[j];
      }
      *MolVar += EZNA * Var;
      *IntMolVar += EZNA * IntVar;
   }
 
}  /* End of CalcVariances() */
 
/*************************************************/
/* FUNCTION CalcMassRange - called by main()     */
/*************************************************/
void CalcMassRange(int *MassRange, double MolVar, int charge, int type)
{
   int i;
 
   if ((type == 1) || (charge == 0))
     *MassRange = (int)(sqrt(1.+MolVar)*10);
   else
     *MassRange = (int)(sqrt(1.+MolVar)*10/charge);  /* +/- 5 sd's : Multiply charged */
 
   /* Set to nearest (upper) power of 2 */
   for (i=1024; i>0; i/=2)
   {
      if (i < *MassRange)
      {
	 *MassRange = i * 2;
	 i = 0;
      }
   }
 
}  /* End of CalcMassRange() */
 
/*************************************************/
/* FUNCTION AddElement - called by ParseMF()     */
/*************************************************/
void AddElement(char Atom[3], int Ecount, long Acount)
{
   int Z, FOUND=0;
 
   for (Z=1; Z<=(MAXAtomNo); Z++)
   {
      if (strcmp(Atom,EZS) == 0)
      {
       if (EZNA != 0)
       {
	 printf("\nError - the element %s has been entered twice in molecular formula\n", EZS);
         exit(-1);
       }
       else
       {
          AtomicNum[Ecount] = Z;  /* AtomicNum is global */
	  EZNA = Acount;
	  // EZW = (int *)malloc((EZNI+1)*sizeof(int));
	  EZW[EZNI] = 0;
          Z=MAXAtomNo+1;
	  FOUND=1;
       }
      }
   }
   if (!FOUND)
   {
      printf("\nError - Unknown element in Molecular Formula\n");
      exit(-1);
   }
}
 
/*************************************************/
/* FUNCTION ParseMF - called by main()           */
/*************************************************/
int ParseMF(char MF[], int *elementcount)
{
   int  i, COND, ERRFLAG;
   long atomcount;
   char Atom[3], ch, errorch;
 
   atomcount=0; COND=0; ERRFLAG=0;
   Atom[0] = Atom[1] = Atom[2] = 0;
   for (i=0; (unsigned)i<=strlen(MF); i++)
   {
      ch = MF[i];
      if (isspace(ch)) ch = 0;
      switch (COND)
      {
	 case 0: if (isupper(ch))
		  {
		     Atom[0] = ch;
		     COND = 1;
		  }
		  else
		  {
		    COND = -1;
		    errorch = ch;
		  }
		  break;  /* out of case 0 */
 
	  case 1: if (isupper(ch))
		  {
		     AddElement(Atom,(*elementcount)++,1);
		     Atom[0] = 0;
		     COND = 0;
		     i--;
		  }
		  else
		  {
		     if (islower(ch))
		     {
			Atom[1] = ch;
			COND = 2;
		     }
		     else
		     {
			if (isdigit(ch))
			{
			   atomcount = atoi(&ch);
			   COND = 3;
			}
			else
			{
			   if (ch == 0)
			   {
			      AddElement(Atom,(*elementcount)++,1);
			   }
			   else
			   {
			      COND = -1;
			      errorch = ch;
			   }
			}
		     }
		  }
		  break;  /* out of case 1 */
 
	  case 2: if (isupper(ch))
		  {
		     AddElement(Atom,(*elementcount)++,1);
		     Atom[0] = ch; Atom[1] = 0;
		     COND = 1;
                  }
                  else
		  {
                     if (isdigit(ch))
                     {
			atomcount = atoi(&ch);
                        COND = 3;
                     }
                     else
                     {
			if (ch == 0)  AddElement(Atom,(*elementcount)++,1);
			else
			{
			   COND = -1;
			   errorch = ch;
			}
		     }
                  }
                  break;  /* out of case 2 */
 
	  case 3: if (isupper(ch))
		  {
		     AddElement(Atom,(*elementcount)++,atomcount);
		     atomcount = 0;
		     Atom[0] = Atom[1] = 0;
		     COND = 0;
		     i--;
                  }
                  else
                  {
		     if (isdigit(ch)) atomcount = atomcount*10+atoi(&ch);
                     else
		     {
			if (ch == 0)
			{
			   AddElement(Atom,(*elementcount)++,atomcount);
			   COND = 0;
			}
			else
			{
			   COND = -1;
			   errorch = ch;
			}
		     }
                  }
		  break;  /* out of case 3 */
 
	 case -1: ERRFLAG = -1;
		  i = strlen(MF) + 1;  /* skip out of loop */
                  break;  /* out ot case -1 */
 
      }  /* end switch */
   }  /* end for i ... */
   if (ERRFLAG)
   {
      printf("\nError in format of input...  The character '%c' is invalid\n",errorch);
      printf("Hit any key to continue...");
      getchar();
      return(-1);
   }
   else return(0);
}
 
/*************************************************/
/* FUNCTION CalcFreq - called by main()          */
/*    Could be done with less code, but this     */
/*    saves a few operations.                    */
/*************************************************/
void CalcFreq(double FreqData[], int Ecount, long NumPoints, int MassRange, long MassShift)
{
   int    i, j, k, Z;
   double real, imag, freq, X, theta, r, tempr;
   double a, b, c, d;
 
   /* Calculate first half of Frequency Domain (+)masses */
   for (i=1; i<=NumPoints/2; i++)
   {
      freq = (double)(i-1)/MassRange;
      r = 1;
      theta = 0;
      for (j=0; j<Ecount; j++)
      {
	 Z = AtomicNum[j];
	 real = imag = 0;
	 for (k=0; k<EZNI; k++)
	 {
	    X = TWOPI * EZI[k] * freq;
	    real += EZP[k] * cos(X);
	    imag += EZP[k] * sin(X);
	 }
 
	 /* Convert to polar coordinates, r then theta */
	 tempr = sqrt(real*real+imag*imag);
	 r *= pow(tempr,EZNA);
	 if (real > 0) theta += EZNA * atan(imag/real);
	 else if (real < 0) theta += EZNA * (atan(imag/real) + PI);
	      else if (imag > 0) theta += EZNA * HALFPI;
		   else theta += EZNA * -HALFPI;
 
      }  /* end for(j) */
 
      /* Convert back to real:imag coordinates and store */
      a = r * cos(theta);
      b = r * sin(theta);
      c = cos(TWOPI*MassShift*freq);
      d = sin(TWOPI*MassShift*freq);
      FreqData[2*i-1] = a*c - b*d; /* real data in odd index */
      FreqData[2*i] = b*c + a*d;   /* imag data in even index */
 
   }  /* end for(i) */
 
   /* Calculate second half of Frequency Domain (-)masses */
   for (i=NumPoints/2+1; i<=NumPoints; i++)
   {
      freq = (double)(i-NumPoints-1)/MassRange;
      r = 1;
      theta = 0;
      for (j=0; j<Ecount; j++)
      {
	 Z = AtomicNum[j];
	 real = imag = 0;
	 for (k=0; k<EZNI; k++)
	 {
	    X = TWOPI * EZI[k] * freq;
	    real += EZP[k] * cos(X);
	    imag += EZP[k] * sin(X);
	 }
 
	 /* Convert to polar coordinates, r then theta */
	 tempr = sqrt(real*real+imag*imag);
	 r *= pow(tempr,EZNA);
	 if (real > 0) theta += EZNA * atan(imag/real);
	 else if (real < 0) theta += EZNA * (atan(imag/real) + PI);
	      else if (imag > 0) theta += EZNA * HALFPI;
		   else theta += EZNA * -HALFPI;
 
      }  /* end for(j) */
 
      /* Convert back to real:imag coordinates and store */
      a = r * cos(theta);
      b = r * sin(theta);
      c = cos(TWOPI*MassShift*freq);
      d = sin(TWOPI*MassShift*freq);
      FreqData[2*i-1] = a*c - b*d; /* real data in odd index */
      FreqData[2*i] = b*c + a*d;   /* imag data in even index */
 
   }  /* end of for(i) */
 
}  /* End of CalcFreq() */
 
/*************************************************/
/* FUNCTION Four1 - called by main()             */
/*    Taken from Numerical Recipies in C, 2nd Ed */
/*    Changed to work with double (not float).   */
/*    If isign=1 FFT, isign=-1 IFFT              */
/*************************************************/
void Four1(double Data[], unsigned long nn, int isign)
{
   unsigned long i, j, m, n, mmax, istep;
   double wr, wpr, wpi, wi, theta;
   double wtemp, tempr, tempi;
 
   /* Perform bit reversal of Data[] */
   n = nn << 1;
   j=1;
   for (i=1; i<n; i+=2)
   {
      if (j > i)
      {
	 wtemp = Data[i];
	 Data[i] = Data[j];
	 Data[j] = wtemp;
	 wtemp = Data[i+1];
	 Data[i+1] = Data[j+1];
	 Data[j+1] = wtemp;
      }
      m = n >> 1;
      while (m >= 2 && j > m)
      {
	 j -= m;
	 m >>= 1;
      }
      j += m;
   }
 
   /* Perform Danielson-Lanczos section of FFT */
   n = nn << 1;
   mmax = 2;
   while (n > mmax)  /* Loop executed log(2)nn times */
   {
      istep = mmax << 1;
      theta = isign * (TWOPI/mmax);  /* Initialize the trigonimetric recurrance */
      wtemp = sin(0.5*theta);
      wpr = -2.0*wtemp*wtemp;
      wpi = sin(theta);
      wr = 1.0;
      wi = 0.0;
      for (m=1; m<mmax; m+=2)
      {
	 for (i=m; i<=n; i+=istep)
	 {
	    j = i+mmax;                       /* The Danielson-Lanczos formula */
	    tempr = wr*Data[j]-wi*Data[j+1];
	    tempi = wr*Data[j+1]+wi*Data[j];
	    Data[j] = Data[i]-tempr;
	    Data[j+1] = Data[i+1]-tempi;
	    Data[i] += tempr;
	    Data[i+1] += tempi;
	 }
	 wr = (wtemp=wr)*wpr-wi*wpi+wr;
	 wi = wi*wpr+wtemp*wpi+wi;
      }
      mmax = istep;
   }
 
   /* Normalize if FT */
   if (isign == 1)
     for (i=1; i<=nn; i++)
     {
	Data[2*i-1] /= nn;
	Data[2*i] /= nn;
     }
 
}  /* End of Four1() */
 
/*************************************************/
/* FUNCTION OutputData - called by main()        */
/*************************************************/
void OutputData(FILE *filename, double Data[], int NumPoints, int PtsPerAmu,
		float MW, float tempMW, long intMW, long MIintMW, int charge,
		double MolVar, double IntMolVar)
{
   int i;
   double mass, maxint=0, ratio, CorrIntMW;
 
   /* Normalize intensity to 0%-100% scale */
   for (i=1; i<2*NumPoints; i+=2)
   {
      if (Data[i] > maxint) maxint = Data[i];
   }
   for (i=1; i<2*NumPoints; i+=2)
   {
      Data[i] = 100 * Data[i]/maxint;
   }
 
   if (IntMolVar == 0) ratio = 1;
   else ratio = sqrt(MolVar) / sqrt(IntMolVar);
   CorrIntMW = tempMW * ratio;
   for (i=NumPoints/2+1; i<=NumPoints; i++)
   {
      mass = (double)(i-NumPoints-1)/PtsPerAmu + intMW;
/*      mass += MIMW - MIintMW; */
      mass *= ratio;
      mass += MW - CorrIntMW;
      mass /= charge;
      fprintf(filename,"%12.8f %6.2f\n",mass,fabs(Data[2*i-1]));
   }
   for (i=1; i<=NumPoints/2; i++)
   {
      mass = (double)(i-1)/PtsPerAmu + intMW;
/*      mass += MW - MIintMW; */
      mass *= ratio;
      mass += MW - CorrIntMW;
      mass /= charge;
      fprintf(filename,"%12.8f %6.2f\n",mass,fabs(Data[2*i-1]));
   }
 
   fclose(filename);
 
}  /* End of OutputData() */
 
 
/*************************************************/
/* FUNCTION main() - main block of FFTISO        */
/*************************************************/
int
main(int argc, char **argv)
{
   int 	 j, k, Z;
   int	 NumElements=0;			/* Number of elements in molecular formula */
   int	 Charge;			/* Charge on ion */
   int	 MassRange;
   int   PtsPerAmu;
   long  NumPoints;			/* Working # of datapoints (real:imag) */
   char	 MolForm[41];			/* 40 characters max in molecular formula */
   double *FreqData;			/* Array of real:imaginary frequency values for FFT */
   float MW;
   double MIMW, tempMW, MolVar, IntMolVar;
   long intMW, MIintMW;
 
   if (argc<2 || argc>3) 
   { fprintf(stderr,"Usage: isotopes molecular_formula [charge]\n"
		    "prints intensities in the m/z peak\n"
		    "(derived from Alan Rockwood's mercury6.c)\n"
                    "Examples:\n"
		    "isotopes C12H14ClNO\n"
		    "isotopes C12H14ClNO 2\n"
		    "isotopes \"C12 H14 Cl N O\"\n"
            );
     exit(1);
   }

   /**********************************************************************/
   /*  Beginning of main code block                                      */
   /**********************************************************************/
 
   strcpy(MolForm,argv[1]);
   if (ParseMF(MolForm,&NumElements) == -1) 
   { fprintf(stderr,"Illegal molecular formula\n");
     exit(1);
   }
 
   Charge=1;
   if (argc>2) Charge=atoi(argv[2]);
 
   MW = MIMW = tempMW = 0; intMW = MIintMW = 0;
   for (j=0; j<NumElements; j++)
   {
      Z = AtomicNum[j];
      for (k=0; k<EZNI; k++)
      {
	 MW += EZNA * EZM[k] * EZP[k];
	 tempMW += EZNA * EZI[k] * EZP[k];
	 if (k==0)
	 {
	    MIMW += EZNA * EZM[k];
	    MIintMW += EZNA * EZI[k];
	 }
      }
   }
   MW -= ElectronMass * Charge;
   tempMW -= ElectronMass * Charge;
   MIMW -= ElectronMass * Charge;
   intMW = (long)(tempMW+0.5);
   if (Charge != 0)
   {
      fprintf(stderr,"Average Molecular Weight: %.3f, at m/z: %.3f\n",MW,MW/abs(Charge));
      fprintf(stderr,"Average Integer MW: %ld, at m/z: %.3f\n\n",intMW,(float)intMW/abs(Charge));
   }
   else
   {
      printf("Average Molecular Weight: %.3f\n",MW);
      printf("Average Integer MW: %ld\n\n",intMW);
   }
 
 
   /* Calculate mass range to use based on molecular variance */
   CalcVariances(&MolVar,&IntMolVar,NumElements);
   CalcMassRange(&MassRange,MolVar,Charge,1);
   PtsPerAmu = 1;
 
   /* Allocate memory for Axis arrays */
   NumPoints = MassRange * PtsPerAmu;
   if((FreqData = (double *)malloc((2*NumPoints+1)*sizeof(double))) == 0)
   {
      printf("\nMemory allocation error!\n");
      exit(1);
   }
 
   /* Start isotope distribution calculation */
   CalcFreq(FreqData,NumElements,NumPoints,MassRange,-intMW);
 
   Four1(FreqData,NumPoints,-1);
 
   if (Charge == 0) Charge = 1;
   OutputData(stdout,FreqData,NumPoints,PtsPerAmu,MW,tempMW,intMW,MIintMW,abs(Charge),MolVar,IntMolVar);
 
   free(FreqData);
   exit(0);
 
}  /* End of Program FFTISO.C */

