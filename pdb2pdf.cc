//                              -*- Mode: C++ -*- 
// pdb2pdf.cc
// Copyright © 2006 Laboratoire de Bioinformatique Fonctionnelle et Structurale
//                  Université de Montréal.
// Author           : Romain Rivière <rivierer@iro.umontreal.ca>
// Created On       : Wed Jun  14 12:34:56 2006
//  


#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#define Pi (3.141592653)
#define MULTI (4)
#define RAYON (4)
#define PACKAGE "PDB2PDF"
#define VERSION "0.2"

#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <cmath>

static inline float safe_norm(float x1, float y1, float x2, float y2) {
  float n = std::sqrt((x1-x2)*(x1-x2)+(y1-y2)*(y1-y2));
  return (n < 1e-6f) ? 1e-6f : n;
}

#ifdef ENABLE_LONG_OPTIONS
#include <getopt.h>
#endif

extern "C" {
#include "cliquer/cliquer.h"
}

#include "color.h"

#include <fstream>
#include <sstream>
#include <stdlib.h>
#include <sys/types.h>
#include <unistd.h>
#include "pdflib.h"

#include "mccore/Binstream.h"
#include "mccore/GraphModel.h"
#include "mccore/Messagestream.h"
#include "mccore/ModelFactoryMethod.h"
#include "mccore/Molecule.h"
#include "mccore/Pdbstream.h"
#include "mccore/Relation.h"
#include "mccore/ResId.h"
#include "mccore/Residue.h"
#include "mccore/PropertyType.h"

#include "Gor.h"

using namespace mccore;
using namespace std;


const char* shortopts = "o:i:c:t:g:p:w:m:hH?Vfbnajsrdxl";
const char* inputFile = 0;
const char* outputFile = 0;
const char* coordFile = 0;
const char* colorFile = 0;
float page_width = (float)letter_width;
float page_height = (float)letter_height;
bool dbases = false;
bool res_ordre = false;
bool s_mode = false;
bool type_annotate = false;
bool naview_coord = false;
bool comments = false;
bool extended = false;
bool page_size = false;
bool adjust_size = false;
bool secondaire = false;
bool sorted = false;
bool keeprna=false;
double scale=0.0;
int value=0;
string type_str ("");
string pdbfile ("");

int naview_xy_coordinates(short *pair_table, float *X, float *Y);

class comp_model : public binary_function< const AbstractModel * ,const AbstractModel * , bool >
{
    
public:
    
  bool operator() (const AbstractModel * left, const AbstractModel * right) const 
  {
    Gor g1=charge_pdb(const_cast<GraphModel &>((const GraphModel &)*left),false);
    Gor g2=charge_pdb(const_cast<GraphModel &>((const GraphModel &)*right),false);

    set <int> st1;

    for(unsigned int i=0;i<g1.size();++i)
      st1.insert(i);

    set < set <int> > s1;

    vector < char * > out1;

    s1.insert(st1);

    g1.subdigraph2string(s1,g1.size(),&out1);
    set <int> st2;

    for(unsigned int i=0;i<g2.size();++i)
      st2.insert(i);

    set < set <int> > s2;

    vector < char * > out2;

    s2.insert(st2);

    g2.subdigraph2string(s2,g2.size(),&out2);

    if (strcmp(*(out1.begin()),*(out2.begin()))!=0)
      return(strcmp(*(out1.begin()),*(out2.begin()))<0);

    g1=charge_pdb(const_cast<GraphModel &>((const GraphModel &)*left),true);
    g2=charge_pdb(const_cast<GraphModel &>((const GraphModel &)*right),true);

    out1.clear();

    g1.subdigraph2string(s1,g1.size(),&out1);
 
    out2.clear();

    g2.subdigraph2string(s2,g2.size(),&out2);

    return(strcmp(*(out1.begin()),*(out2.begin()))<0);

  }


  Gor charge_pdb (GraphModel &model, bool seq) const {
    Gor g;
    GraphModel::iterator it;
    map< ResId, int > tab;
    int nb = 0;
    
    for (it = model.begin (); model.end () != it; ++it) {
      Residue &ref = *it;
      tab[ref.getResId()] = nb;
      if (seq)
	// ATTENTION aux bases modifiees ...
	g.set_node (nb, g.nodeColor (((const char*) *ref.getType ())[2]));
      else 
	g.set_node (nb,g.nodeColor ('A'));
      nb++;
    }
    
    for (it = model.begin (); model.end () != it; ++it) {
      Residue &ref = *it;
      list< Residue* > neighboors = model.neighborhood (&ref);
      list< Residue* >::iterator rit;
      
      for (rit = neighboors.begin (); neighboors.end () != rit; ++rit) {
	Residue &res = **rit;
	Relation &rel = *(model.getEdge (&ref, &res));
	
	if (rel.is (PropertyType::pAdjacent5p)) {
	  if (rel.isPairing ())       g.add_link (tab[ref.getResId ()], tab[res.getResId ()], g.relationColor ('>'));
	  else if (rel.isStacking ()) g.add_link (tab[ref.getResId ()], tab[res.getResId ()], g.relationColor ('H'));
	  else                        g.add_link (tab[ref.getResId ()], tab[res.getResId ()], g.relationColor ('L'));
	} else if (rel.is (PropertyType::pAdjacent3p)) {
	  if (rel.isPairing ())       g.add_link (tab[ref.getResId ()], tab[res.getResId ()], g.relationColor ('<'));
	  else if (rel.isStacking ()) g.add_link (tab[ref.getResId ()], tab[res.getResId ()], g.relationColor ('R'));
	  else                        g.add_link (tab[ref.getResId ()], tab[res.getResId ()], g.relationColor ('A'));
	} else if (rel.isPairing ()) {
	  g.add_link (tab[ref.getResId ()], tab[res.getResId ()], g.relationColor ('P'));
	} else if (rel.isStacking ()) {
	  g.add_link (tab[ref.getResId ()], tab[res.getResId ()], g.relationColor ('S'));
	}
	
      }
    }

    return g;
  }
  
};


void
PDF_setfullColor(PDF * p,fullColor c) {

  PDF_setrgbcolor(p,c.r,c.g,c.b);
  PDF_setrgbcolor_stroke(p,c.r,c.g,c.b);
  PDF_setrgbcolor_fill(p,c.br,c.bg,c.bb);
}


void 
usage() {
  gOut (0) << "usage: " << PACKAGE
	   << " [-hHbfsrnjagxV] [-t ASPB] [-m factor] [-w value] [-p <filename>] [-g widthxheight] [-i <filename>] [-o <filename>] [-c <filename>]" 
	   << endl;

}

void 
help() {
  
  gOut (0) << "  -o <file>            pdf file in which to write the drawings" << endl
	   << "  -i <file>            pdb file from which to read the models" << endl
	   << "  -c <file>            coordinates file" << endl
	   << "  -p <file>            paint color file" << endl
           << "  -g widthxheight      width and height of the page" << endl
	   << "  -t ASPB              types of annotation to consider" << endl
	   << "  -m factor            scale factor for the file coordinates" << endl
	   << "  -w value             with numbering every <value> nucleotides" << endl
	   << "  -n                   use naview coordinates" << endl
	   << "  -j                   add comments to the pdf" << endl
	   << "  -s                   simple mode" << endl
	   << "  -l                   group models by canonical labels" << endl
           << "  -d                   draw only secondary structure"<<endl
           << "  -a                   adjust the page to fit the coordinate"<<endl
	   << "  -b                   draw nucleotides symbols" << endl
	   << "  -f                   use ResID for residue ordering" << endl
	   << "  -r                   keep only RNA nucleotides" << endl
	   << "  -x                   use title information" << endl
	   << "  -H                   this help" << endl
	   << "  -V                   print the software version info" << endl
	   << endl ;
  
}

void 
version() {

  gOut (0) << PACKAGE << " " << VERSION << " (" << __DATE__ << ")" << endl
	   << endl;
}

void
read_options (int argc, char *argv[])
{
  int c;
  char tmpc;
  stringstream is;

  while ((c = getopt (argc, argv, shortopts)) != EOF)
    {
      switch (c)
	{
	
	case 'o':
	  outputFile = optarg;
	  break;
	case 'i':
	  inputFile = optarg;
	  pdbfile=string(optarg);
	  break;
	case 'c':
	  coordFile = optarg;
	  break;
	case 'p':
	  colorFile= optarg;
	  break;
	case 'n':
	  naview_coord = true;
	  break;
	case 'a':
	  adjust_size =true;
	  break;
	case 'g':
	  is<<optarg;
	  is>>page_width;
	  is>>tmpc;
	  is>>page_height;
	  page_size= true;
	  break;
	case 't':
	  type_annotate=true;
	  type_str=string(optarg);
	  break;
	case 'm':
	  scale=atof(optarg);
	  break;
	case 'w':
	  value=atoi(optarg);
	  break;	
	case 'x':
	  extended=true;
	  break;
	case 'b':
	  dbases = true;
	  break;
	case 'd':
	  secondaire = true;
	  break;
	case 's':
	  s_mode = true;
	  break;
	case 'l':
	  sorted = true;
	  break;
	case 'f':
	  res_ordre = true;
	  break;
	case 'r':
	  keeprna = true;
	  break;
	case 'j':
	  comments = true;
	  break;
	case 'h':
	case 'H':
	case '?':
	  usage ();
	  help ();
	  exit (EXIT_SUCCESS);
	  break;
	case 'V':
	  version ();
	  exit (EXIT_SUCCESS);
	  break;
	default:
	  usage ();
	  exit (EXIT_FAILURE);
	}
    }
}



char 
getFaceS(Relation & rel) {
  return  ((*rel.getRefFace()).toString())[0];
}

char 
getFaceD(Relation & rel) {
  return  ((*rel.getResFace()).toString())[0];
}

void 
PDF_drawRect(PDF * p, float x1,float y1,float x2,float y2,float x3,float y3,float x4,float y4) {

  PDF_moveto(p,x1,y1);
  PDF_lineto(p,x2,y2);
  PDF_lineto(p,x3,y3);
  PDF_lineto(p,x4,y4);
}

void 
PDF_drawFleche(PDF * p, float x1,float y1,float x2,float y2,float x3,float y3) {

  PDF_moveto(p,x1,y1);
  PDF_lineto(p,x2,y2);
  PDF_lineto(p,x3,y3);
}

void 
PDF_drawTriangle(PDF * p, float x1,float y1,float x2,float y2,float x3,float y3) {

  PDF_moveto(p,x1,y1);
  PDF_lineto(p,x2,y2);
  PDF_lineto(p,x3,y3);
}

void 
PDF_drawPairing(PDF* p,float x1,float y1,float x2,float y2,fullColor c=black) {

  float t=RAYON;
  float cx=(x1+x2)/2;
  float cy=(y1+y2)/2;
 
  PDF_setfullColor(p,c);
  //PDF_setrgbcolor_fill(p,0,0,0);
  //PDF_setrgbcolor_stroke(p,0,0,0);
  
  PDF_circle(p,cx,cy,t);
  PDF_closepath_fill_stroke (p);
  
}

void 
PDF_drawW(PDF* p,float x1,float y1,float x2,float y2,int fill, fullColor c=black) {

  float t=RAYON;
  float cx=(x1+x2)/2;
  float cy=(y1+y2)/2;
 
  if (fill==1) {
    PDF_setfullColor(p,c);
    //Pdf_setrgbcolor_fill(p,0,0,0);
    //PDF_setrgbcolor_stroke(p,0,0,0);
  }
  else {
    PDF_setfullColor(p,c);
    PDF_setrgbcolor_fill(p,1,1,1);
    //PDF_setrgbcolor_stroke(p,0,0,0);
  }
  PDF_circle(p,cx,cy,t);
  PDF_closepath_fill_stroke (p);
  
}

void 
PDF_drawH(PDF* p,float x1,float y1,float x2,float y2,int fill, fullColor c=black) {

  float t=MULTI;
  float norm=safe_norm(x1,y1,x2,y2);
  float lx=t*(x2-x1)/norm;
  float ly=t*(y2-y1)/norm;
  float ny=t*(x1-x2)/norm;
  float nx=t*(y2-y1)/norm;
  float cx=(x1+x2)/2;
  float cy=(y1+y2)/2;

  if (fill==1) {
    PDF_setfullColor(p,c);
    //PDF_setrgbcolor_fill(p,0,0,0);
    //PDF_setrgbcolor_stroke(p,0,0,0);
  }
  else {
    PDF_setfullColor(p,c);
    PDF_setrgbcolor_fill(p,1,1,1);
    //PDF_setrgbcolor_stroke(p,0,0,0);
  }
  PDF_drawRect(p,cx+nx-lx,cy+ny-ly,cx+nx+lx,cy+ny+ly,cx-nx+lx,cy-ny+ly,cx-nx-lx,cy-ny-ly);
  PDF_closepath_fill_stroke (p);
}

void 
PDF_drawS(PDF* p,float x1,float y1,float x2,float y2,int fill,fullColor c=black) {

  float t=MULTI;
  float norm=safe_norm(x1,y1,x2,y2);
  float lx=t*(x2-x1)/norm;
  float ly=t*(y2-y1)/norm;
  float ny=t*(x1-x2)/norm;
  float nx=t*(y2-y1)/norm;
  float cx=(x1+x2)/2;
  float cy=(y1+y2)/2;

  if (fill==1) {
    PDF_setfullColor(p,c);
    //PDF_setrgbcolor_fill(p,0,0,0);
    //PDF_setrgbcolor_stroke(p,0,0,0);
  }
  else {
    PDF_setfullColor(p,c);
    PDF_setrgbcolor_fill(p,1,1,1);
    //PDF_setrgbcolor_stroke(p,0,0,0);
  }
  PDF_drawTriangle(p,cx+nx-lx,cy+ny-ly,cx+lx,cy+ly,cx-nx-lx,cy-ny-ly);
  PDF_closepath_fill_stroke (p);
  

}

void 
PDF_drawOut(PDF* p,float x1,float y1,float x2,float y2,fullColor c=black) {

  float t=MULTI;
  float norm=safe_norm(x1,y1,x2,y2);
  float lx=1.5*t*(x2-x1)/norm;
  float ly=1.5*t*(y2-y1)/norm;
  float ny=t*(x1-x2)/norm;
  float nx=t*(y2-y1)/norm;
  float cx=(x1+x2)/2;
  float cy=(y1+y2)/2;

  PDF_setfullColor(p,c);
  //PDF_setrgbcolor(p,0,0,0);
  PDF_drawFleche(p,cx+nx-lx/2,cy+ny-ly/2,cx-lx-lx/2,cy-ly-ly/2,cx-nx-lx/2,cy-ny-ly/2);
  PDF_stroke(p);

  PDF_drawFleche(p,cx+nx+lx/2,cy+ny+ly/2,cx+lx+lx/2,cy+ly+ly/2,cx-nx+lx/2,cy-ny+ly/2);
  PDF_stroke(p);
}

void 
PDF_drawIn(PDF* p,float x1,float y1,float x2,float y2,fullColor c=black) {

  float t=MULTI;
  float norm=safe_norm(x1,y1,x2,y2);
  float lx=1.5*t*(x2-x1)/norm;
  float ly=1.5*t*(y2-y1)/norm;
  float ny=t*(x1-x2)/norm;
  float nx=t*(y2-y1)/norm;
  float cx=(x1+x2)/2;
  float cy=(y1+y2)/2;

  PDF_setfullColor(p,c);
  //PDF_setrgbcolor(p,0,0,0);
  PDF_drawFleche(p,cx+nx+lx+lx/4,cy+ny+ly+ly/4,cx+lx/4,cy+ly/4,cx-nx+lx+lx/4,cy-ny+ly+ly/4);
  PDF_stroke(p);

  PDF_drawFleche(p,cx+nx-lx-lx/4,cy+ny-ly-ly/4,cx-lx/4,cy-ly/4,cx-nx-lx-lx/4,cy-ny-ly-ly/4);
  PDF_stroke(p);
}

void 
PDF_drawUp(PDF* p,float x1,float y1,float x2,float y2,fullColor c=black) {

  float t=MULTI;
  float norm=safe_norm(x1,y1,x2,y2);
  float lx=1.5*t*(x2-x1)/norm;
  float ly=1.5*t*(y2-y1)/norm;
  float ny=t*(x1-x2)/norm;
  float nx=t*(y2-y1)/norm;
  float cx=(x1+x2)/2;
  float cy=(y1+y2)/2;

  PDF_setfullColor(p,c);
  //PDF_setrgbcolor(p,0,0,0);
  PDF_drawFleche(p,cx+nx-lx,cy+ny-ly,cx,cy,cx-nx-lx,cy-ny-ly);
  PDF_stroke(p);

  PDF_drawFleche(p,cx+nx,cy+ny,cx+lx,cy+ly,cx-nx,cy-ny);
  PDF_stroke(p);
  
}

void 
PDF_drawDown(PDF* p,float x1,float y1,float x2,float y2,fullColor c=black) {

  float t=MULTI;
  float norm=safe_norm(x1,y1,x2,y2);
  float lx=1.5*t*(x2-x1)/norm;
  float ly=1.5*t*(y2-y1)/norm;
  float ny=t*(x1-x2)/norm;
  float nx=t*(y2-y1)/norm;
  float cx=(x1+x2)/2;
  float cy=(y1+y2)/2;

  PDF_setfullColor(p,c);
  //PDF_setrgbcolor(p,0,0,0);
  PDF_drawFleche(p,cx+nx+lx,cy+ny+ly,cx,cy,cx-nx+lx,cy-ny+ly);
  PDF_stroke(p);

  PDF_drawFleche(p,cx+nx,cy+ny,cx-lx,cy-ly,cx-nx,cy-ny);
  PDF_stroke(p);
 
}

void 
PDF_drawStack(PDF* p,float x1,float y1,float x2,float y2,fullColor c=black) {

  float t=MULTI;
  float norm=safe_norm(x1,y1,x2,y2);
  float ny=t*(x1-x2)/norm;
  float nx=t*(y2-y1)/norm;
  float cx=(x1+x2)/2;
  float cy=(y1+y2)/2;

  PDF_save(p);
  PDF_setfullColor(p,c);
  //PDF_setrgbcolor(p,0,0,0);
  PDF_setlinewidth(p,4);
  PDF_moveto(p,cx+nx,cy+ny);
  PDF_lineto(p,cx-nx,cy-ny);
  PDF_stroke(p);
  PDF_restore(p);

}

void
PDF_drawModel(PDF *p, GraphModel &model, vector <float> & tabx,vector <float> & taby, tabColor * tabc=NULL) {
  GraphModel::iterator it;
  int n=model.size();
  
  // Affichage des aretes
  
  vector < string > bases;

  for (it = model.begin (); model.end () != it; ++it)
    {
      Residue &ref = *it;
      list< Residue* > neighboors = model.neighborhood (&ref);
      list< Residue* >::iterator rit; 
      
      // recuperation du type de bases

      string c;
      string t=((*(ref.getType())).toString());
      if (t[0]=='R')
	c+=t[2];
      else
	c+=t[t.size()-1]-'A'+'a';

      bases.push_back(c);
      
      for (rit = neighboors.begin (); neighboors.end () != rit; ++rit)
	{
	  
	  Residue &res = **rit;
	  Relation &rel = *(model.getEdge (&ref, &res));

	  // recuperation des numeros des noeuds...
	  
	  int n1=model.find(ref.getResId())-model.begin();
	  int n2=model.find(res.getResId())-model.begin();
	  
	  // Affichage des liens
	  
	  if (n1>n2) {
	    
	    float x1=tabx[n1];
	    float x2=tabx[n2];
	    float y1=taby[n1];
	    float y2=taby[n2];
	    
	    //float cx=(x1+x2)/2;
	    //float cy=(y1+y2)/2;
	    
	    fullColor c=black;

	    ostringstream os;
	    os<<ref;
	    string s(os.str());
	    ostringstream os2;
	    os2<<res;
	    string t(os2.str());

	    if (tabc!=NULL)
	      if (tabc->edges.find(make_pair(s,t))!=tabc->edges.end())
		c=dupstroke(tabc->edges.find(make_pair(s,t))->second);
	    
	    PDF_setfullColor(p,c);

	    if (rel.is(PropertyType::pAdjacent3p)||rel.is(PropertyType::pAdjacent5p)){
	      PDF_save(p);
	      //PDF_setrgbcolor(p,0,0,0);
	      PDF_setlinewidth(p,2);
	      PDF_moveto(p,x1,y1);
	      PDF_lineto(p,x2,y2);
	      PDF_stroke(p);
	      PDF_restore(p);
	    }
	    else {		
	      //PDF_setrgbcolor(p,0,0,0);
	      PDF_moveto(p,x1,y1);
	      PDF_lineto(p,x2,y2);
	      PDF_stroke(p);
	    }
	  }
	}
    }
  
  // affichage des types sur les aretes
  
  for (it = model.begin (); model.end () != it; ++it)
    {
      Residue &ref = *it;
      list< Residue* > neighboors = model.neighborhood (&ref);
      list< Residue* >::iterator rit; 
            
      for (rit = neighboors.begin (); neighboors.end () != rit; ++rit)
	{
	  
	  Residue &res = **rit;
	  Relation &rel = *(model.getEdge (&ref, &res));
	  
	  // recuperation des numeros des noeuds...
	  
	  int n1=model.find(ref.getResId())-model.begin();
	  int n2=model.find(res.getResId())-model.begin();
	  
	  // Affichage des liens
	  
	  if (n1>n2) {
	    
	    float x1=tabx[n1];
	    float x2=tabx[n2];
	    float y1=taby[n1];
	    float y2=taby[n2];
	    
	    float cx=(x1+x2)/2;
	    float cy=(y1+y2)/2;
	    
	    fullColor c=black;
	    
	    ostringstream os;
	    os<<ref;
	    string s(os.str());
	    ostringstream os2;
	    os2<<res;
	    string t(os2.str());

	    if (tabc!=NULL)
	      if (tabc->edges.find(make_pair(s,t))!=tabc->edges.end())
		c=dupstroke(tabc->edges.find(make_pair(s,t))->second);
	    
	    // gestion du stacking
	    
	    if (rel.isStacking()) {
	      if (!s_mode) {
		if (rel.is(PropertyType::pInward))
		  PDF_drawIn(p,x1,y1,x2,y2,c);
		else
		  if (rel.is(PropertyType::pOutward))
		    PDF_drawOut(p,x1,y1,x2,y2,c);
		  else
		    if (rel.is(PropertyType::pUpward))
		      PDF_drawUp(p,x1,y1,x2,y2,c);
		    else
		      if (rel.is(PropertyType::pDownward))
			PDF_drawDown(p,x1,y1,x2,y2,c);
	      }
	      else
		PDF_drawStack(p,x1,y1,x2,y2,c);
	    }
	    // Il faut gerer les faces et pas les relations ....
	    
	    if (!s_mode) {
	      
	      int fill=0;
	    
	      if (rel.is(PropertyType::pCis))
		fill=1;
	      if (rel.is(PropertyType::pTrans)) 
		fill=0;
	      
	      // si les memes faces ...
	      
	      if (getFaceS(rel)==getFaceD(rel)) {
		
		if (getFaceS(rel)=='W') {
		  PDF_drawW(p,x1,y1,x2,y2,fill,c);
		}
		if (getFaceS(rel)=='H') {
		  PDF_drawH(p,x1,y1,x2,y2,fill,c);
		}
		if (getFaceS(rel)=='S') {
		  PDF_drawS(p,x1,y1,x2,y2,fill,c);
		}
	      }	      
	      
	      //sinon, pas les memes faces
	      
	      float x11=2*x1-cx;
	      float x12=x2;
	      float y11=2*y1-cy;
	      float y12=y2;
	      float x21=x1;
	      float x22=2*x2-cx;
	      float y21=y1;
	      float y22=2*y2-cy;
	      
	      if ((getFaceS(rel)=='W')&&(getFaceD(rel)=='S')) {
		PDF_drawW(p,x11,y11,x12,y12,fill,c);
		PDF_drawS(p,x21,y21,x22,y22,fill,c);
		
	      }
	      if ((getFaceS(rel)=='W')&&(getFaceD(rel)=='H')) {
		PDF_drawW(p,x11,y11,x12,y12,fill,c);
		PDF_drawH(p,x21,y21,x22,y22,fill,c);
	      }
	      
	      if ((getFaceS(rel)=='S')&&(getFaceD(rel)=='H')) {
		PDF_drawS(p,x11,y11,x12,y12,fill,c);
		PDF_drawH(p,x21,y21,x22,y22,fill,c);
	      }
	      if ((getFaceS(rel)=='H')&&(getFaceD(rel)=='S')) {
		
		PDF_drawH(p,x11,y11,x12,y12,fill,c);
		PDF_drawS(p,x21,y21,x22,y22,fill,c);
		
	      }
	      if ((getFaceS(rel)=='S')&&(getFaceD(rel)=='W')) {
		PDF_drawS(p,x11,y11,x12,y12,fill,c);
		PDF_drawW(p,x21,y21,x22,y22,fill,c);
		
	      }
	      if ((getFaceS(rel)=='H')&&(getFaceD(rel)=='W')) {
		PDF_drawH(p,x11,y11,x12,y12,fill,c);
		PDF_drawW(p,x21,y21,x22,y22,fill,c);
	      }
	    }
	    else 
	      if (rel.isPairing())
		PDF_drawPairing(p,x1,y1,x2,y2,c);
	  }   
	}
    }
  
  // Affichage des noeuds

  if (dbases) {
    for(int i=0;i<n;i++) {
      fullColor c=white;
      
      ostringstream os;
      os<<model[i];
      string s(os.str());

      if (tabc!=NULL)
	if (tabc->nodes.find(s)!=tabc->nodes.end())
	  c=tabc->nodes.find(s)->second;

      PDF_setrgbcolor(p,c.br,c.bg,c.bb);
      PDF_circle(p,tabx[i],taby[i],5);
      PDF_fill(p); 
      PDF_setrgbcolor(p,c.r,c.g,c.b);
      PDF_circle(p,tabx[i],taby[i],5); 
      PDF_stroke(p);
      int font=PDF_findfont(p,"Helvetica-Bold","host",0);
      PDF_setfont(p,font,8);
      PDF_set_text_pos(p,tabx[i]-3.25,taby[i]-3.1);
      PDF_show(p,string(bases[i]).c_str());
      PDF_setfont(p,font,12);
      if ((value!=0)&&!(i%value)) {
	if (i==0)
	  PDF_set_text_pos(p,tabx[i]-15,taby[i]);      
	else {
	  float ax=(tabx[i]-tabx[i-1]);
	  float ay=(taby[i]-taby[i-1]);
	  float bx=(tabx[i]-tabx[i+1]);
	  float by=(taby[i]-taby[i+1]);
	  float na=sqrt(ax*ax+ay*ay); if (na<1e-6) na=1e-6;
	  float anx=-ay/na;
	  float any=ax/na;
	  float nb=sqrt(bx*bx+by*by); if (nb<1e-6) nb=1e-6;
	  float bnx=by/nb;
	  float bny=-bx/nb;
	  float x=(anx+bnx)/2;
	  float y=(any+bny)/2;
	  float norm=15;
	  PDF_set_text_pos(p,tabx[i]+x*norm-5,taby[i]+y*norm-5);
	}
	ostringstream os;
	os<<model[i].getResId().getResNo();
	PDF_show(p,os.str().c_str());
      }
    }  
  
  }
  else {
    
    for(int i=0;i<n;i++) {
      fullColor c=white;
      
      ostringstream os;
      os<<model[i];
      string s(os.str());

      if (tabc!=NULL)
	if (tabc->nodes.find(s)!=tabc->nodes.end())
	  c=tabc->nodes.find(s)->second;
      PDF_setrgbcolor(p,c.br,c.bg,c.bb);
      PDF_circle(p,tabx[i],taby[i],2);
      PDF_fill(p); 
      PDF_setrgbcolor(p,c.r,c.g,c.b);
      PDF_circle(p,tabx[i],taby[i],2);
      PDF_stroke(p);
      int font=PDF_findfont(p,"Helvetica-Bold","host",0);
      PDF_setfont(p,font,12);
      if ((value!=0)&&!(i%value)) {
	if (i==0)
	  PDF_set_text_pos(p,tabx[i]-15,taby[i]);      
	else {
	  float ax=(tabx[i]-tabx[i-1]);
	  float ay=(taby[i]-taby[i-1]);
	  float bx=(tabx[i]-tabx[i+1]);
	  float by=(taby[i]-taby[i+1]);
	  float na=sqrt(ax*ax+ay*ay); if (na<1e-6) na=1e-6;
	  float anx=-ay/na;
	  float any=ax/na;
	  float nb=sqrt(bx*bx+by*by); if (nb<1e-6) nb=1e-6;
	  float bnx=by/nb;
	  float bny=-bx/nb;
	  float x=(anx+bnx)/2;
	  float y=(any+bny)/2;
	  float norm=15;
	  PDF_set_text_pos(p,tabx[i]+x*norm-5,taby[i]+y*norm-5);
	}
	ostringstream os;
	os<<model[i].getResId().getResNo();
	PDF_show(p,os.str().c_str());
      }
    }  
  }
}

void
PDF_drawModel_secondaire(PDF *p, GraphModel &model, vector <float> & tabx,vector <float> & taby, set < pair <int,int> > & stable, tabColor * tabc=NULL) {
  GraphModel::iterator it;
  int n=model.size();
  
  // Affichage des aretes
  
  vector < string > bases;

  for (it = model.begin (); model.end () != it; ++it)
    {
      Residue &ref = *it;
      list< Residue* > neighboors = model.neighborhood (&ref);
      list< Residue* >::iterator rit; 
      
      // recuperation du type de bases

      string c;
      string t=((*(ref.getType())).toString());
      if (t[0]=='R')
	c+=t[2];
      else
	c+=t[t.size()-1]-'A'+'a';

      bases.push_back(c);
      
      for (rit = neighboors.begin (); neighboors.end () != rit; ++rit)
	{
	  
	  Residue &res = **rit;
	  Relation &rel = *(model.getEdge (&ref, &res));

	  // recuperation des numeros des noeuds...
	  
	  int n1=model.find(ref.getResId())-model.begin();
	  int n2=model.find(res.getResId())-model.begin();
	  
	  // Affichage des liens
	  
	  if (n1>n2) {
	    
	    float x1=tabx[n1];
	    float x2=tabx[n2];
	    float y1=taby[n1];
	    float y2=taby[n2];
	    
	    //float cx=(x1+x2)/2;
	    //float cy=(y1+y2)/2;

	    fullColor c=black;

	    ostringstream os;
	    os<<ref;
	    string s(os.str());
	    ostringstream os2;
	    os2<<res;
	    string t(os2.str());

	    bool in_stable = (stable.find(make_pair(min(n1,n2)+1,max(n1,n2)+1))!=stable.end());
	    bool in_color = (tabc!=NULL && tabc->edges.find(make_pair(s,t))!=tabc->edges.end());
	    bool motif_end = (tabc!=NULL &&
			      (tabc->nodes.find(s)!=tabc->nodes.end() ||
			       tabc->nodes.find(t)!=tabc->nodes.end()));
	    bool is_adj = rel.is(PropertyType::pAdjacent3p)||rel.is(PropertyType::pAdjacent5p);
	    // With -p: only tertiary contacts that involve a highlighted motif
	    // (pairings outside the secondary, or explicitly colored edges).
	    bool draw_tertiary = (tabc==NULL)
	      ? !rel.isPairing()
	      : (motif_end && (rel.isPairing() || in_color));

	    if (tabc!=NULL) {
	      if (in_color)
		c=dupstroke(tabc->edges.find(make_pair(s,t))->second);
	      else if (motif_end && !in_stable && !is_adj) {
		// color tertiary by the motif endpoint
		if (tabc->nodes.find(s)!=tabc->nodes.end())
		  c=dupstroke(tabc->nodes.find(s)->second);
		else
		  c=dupstroke(tabc->nodes.find(t)->second);
	      }
	    }
	    
	    PDF_setfullColor(p,c);

	    if (rel.isPairing()&& in_stable) {
	      if (is_adj)
		{
		  PDF_save(p);
		  //PDF_setrgbcolor(p,0,0,0);
		  PDF_setlinewidth(p,2);
		  PDF_moveto(p,x1,y1);
		  PDF_lineto(p,x2,y2);
		  PDF_stroke(p);
		  PDF_restore(p);
		}
	      else {		
		//PDF_setrgbcolor(p,0,0,0);
		PDF_moveto(p,x1,y1);
		PDF_lineto(p,x2,y2);
		PDF_stroke(p);
	      }
	    }
	    else {
	      if (is_adj){
		
		PDF_save(p);
		//PDF_setrgbcolor(p,0,0,0);
		PDF_setlinewidth(p,2);
		PDF_moveto(p,x1,y1);
		PDF_lineto(p,x2,y2);
		PDF_stroke(p);
		PDF_restore(p);
	      }
	      else if (draw_tertiary) {
		PDF_moveto(p,x1,y1);
		PDF_lineto(p,x2,y2);
		PDF_stroke(p);
	      }
	    }
	    
	  }
	}
    }
  
  // affichage des types sur les aretes
  
  for (it = model.begin (); model.end () != it; ++it)
    {
      Residue &ref = *it;
      list< Residue* > neighboors = model.neighborhood (&ref);
      list< Residue* >::iterator rit; 
            
      for (rit = neighboors.begin (); neighboors.end () != rit; ++rit)
	{
	  
	  Residue &res = **rit;
	  Relation &rel = *(model.getEdge (&ref, &res));
	  
	  // recuperation des numeros des noeuds...
	  
	  int n1=model.find(ref.getResId())-model.begin();
	  int n2=model.find(res.getResId())-model.begin();
	  
	  // Affichage des liens
	  
	  if (n1>n2) {
	    
	    float x1=tabx[n1];
	    float x2=tabx[n2];
	    float y1=taby[n1];
	    float y2=taby[n2];
	    
	    float cx=(x1+x2)/2;
	    float cy=(y1+y2)/2;
	    
	    fullColor c=black;

	    ostringstream os;
	    os<<ref;
	    string s(os.str());
	    ostringstream os2;
	    os2<<res;
	    string t(os2.str());

	    bool in_stable = (stable.find(make_pair(min(n1,n2)+1,max(n1,n2)+1))!=stable.end());
	    bool in_color = (tabc!=NULL && tabc->edges.find(make_pair(s,t))!=tabc->edges.end());
	    bool motif_end = (tabc!=NULL &&
			      (tabc->nodes.find(s)!=tabc->nodes.end() ||
			       tabc->nodes.find(t)!=tabc->nodes.end()));
	    bool is_adj = rel.is(PropertyType::pAdjacent3p)||rel.is(PropertyType::pAdjacent5p);
	    bool draw_tertiary = (tabc==NULL)
	      ? !rel.isPairing()
	      : (motif_end && (rel.isPairing() || in_color));

	    if (tabc!=NULL) {
	      if (in_color)
		c=dupstroke(tabc->edges.find(make_pair(s,t))->second);
	      else if (motif_end && !in_stable && !is_adj) {
		if (tabc->nodes.find(s)!=tabc->nodes.end())
		  c=dupstroke(tabc->nodes.find(s)->second);
		else
		  c=dupstroke(tabc->nodes.find(t)->second);
	      }
	    }
	    
	    PDF_setfullColor(p,c);


	    // gestion du stacking
	    
	    if (rel.isStacking() && (tabc==NULL || (motif_end && in_color))) {
	      if (!s_mode) {
		if (rel.is(PropertyType::pInward))
		  PDF_drawIn(p,x1,y1,x2,y2,c);
		else
		  if (rel.is(PropertyType::pOutward))
		    PDF_drawOut(p,x1,y1,x2,y2,c);
		  else
		    if (rel.is(PropertyType::pUpward))
		      PDF_drawUp(p,x1,y1,x2,y2,c);
		    else
		      if (rel.is(PropertyType::pDownward))
			PDF_drawDown(p,x1,y1,x2,y2,c);
	      }
	      else
		PDF_drawStack(p,x1,y1,x2,y2,c);
	    }
	      // Il faut gerer les faces et pas les relations ....
	     
	    if (in_stable || draw_tertiary) {
	      
	      if (!s_mode) {
		
		int fill=0;
		
		if (rel.is(PropertyType::pCis))
		  fill=1;
		if (rel.is(PropertyType::pTrans)) 
		  fill=0;
		
		// si les memes faces ...
		
		if (getFaceS(rel)==getFaceD(rel)) {
		  
		  if (getFaceS(rel)=='W') {
		    PDF_drawW(p,x1,y1,x2,y2,fill,c);
		  }
		  if (getFaceS(rel)=='H') {
		    PDF_drawH(p,x1,y1,x2,y2,fill,c);
		  }
		  if (getFaceS(rel)=='S') {
		    PDF_drawS(p,x1,y1,x2,y2,fill,c);
		  }
		}	      
		
		//sinon, pas les memes faces
		
		float x11=2*x1-cx;
		float x12=x2;
		float y11=2*y1-cy;
		float y12=y2;
		float x21=x1;
		float x22=2*x2-cx;
		float y21=y1;
		float y22=2*y2-cy;
		
		if ((getFaceS(rel)=='W')&&(getFaceD(rel)=='S')) {
		  PDF_drawW(p,x11,y11,x12,y12,fill,c);
		  PDF_drawS(p,x21,y21,x22,y22,fill,c);
		  
		}
		if ((getFaceS(rel)=='W')&&(getFaceD(rel)=='H')) {
		  PDF_drawW(p,x11,y11,x12,y12,fill,c);
		  PDF_drawH(p,x21,y21,x22,y22,fill,c);
		}
		
		if ((getFaceS(rel)=='S')&&(getFaceD(rel)=='H')) {
		  PDF_drawS(p,x11,y11,x12,y12,fill,c);
		  PDF_drawH(p,x21,y21,x22,y22,fill,c);
		}
		if ((getFaceS(rel)=='H')&&(getFaceD(rel)=='S')) {
		  
		  PDF_drawH(p,x11,y11,x12,y12,fill,c);
		  PDF_drawS(p,x21,y21,x22,y22,fill,c);
		  
		}
		if ((getFaceS(rel)=='S')&&(getFaceD(rel)=='W')) {
		  PDF_drawS(p,x11,y11,x12,y12,fill,c);
		  PDF_drawW(p,x21,y21,x22,y22,fill,c);
		
		}
		if ((getFaceS(rel)=='H')&&(getFaceD(rel)=='W')) {
		  PDF_drawH(p,x11,y11,x12,y12,fill,c);
		  PDF_drawW(p,x21,y21,x22,y22,fill,c);
		}
	      }
	      else 
		if (rel.isPairing())
		  PDF_drawPairing(p,x1,y1,x2,y2,c);

	    }
	  }     
	}
    }
  
  // Affichage des noeuds

  if (dbases) {
    for(int i=0;i<n;i++) {
      fullColor c=white;
      
      ostringstream os;
      os<<model[i];
      string s(os.str());

      if (tabc!=NULL)
	if (tabc->nodes.find(s)!=tabc->nodes.end())
	  c=tabc->nodes.find(s)->second;

      PDF_setrgbcolor(p,c.br,c.bg,c.bb);
      PDF_circle(p,tabx[i],taby[i],5);
      PDF_fill(p); 
      PDF_setrgbcolor(p,c.r,c.g,c.b);
      PDF_circle(p,tabx[i],taby[i],5); 
      PDF_stroke(p);
      int font=PDF_findfont(p,"Helvetica-Bold","host",0);
      PDF_setfont(p,font,8);
      PDF_set_text_pos(p,tabx[i]-3.25,taby[i]-3.1);
      PDF_show(p,string(bases[i]).c_str());
      PDF_setfont(p,font,12);
      if ((value!=0)&&!(i%value)) {
	if (i==0)
	  PDF_set_text_pos(p,tabx[i]-15,taby[i]);      
	else {
	  float ax=(tabx[i]-tabx[i-1]);
	  float ay=(taby[i]-taby[i-1]);
	  float bx=(tabx[i]-tabx[i+1]);
	  float by=(taby[i]-taby[i+1]);
	  float na=sqrt(ax*ax+ay*ay); if (na<1e-6) na=1e-6;
	  float anx=-ay/na;
	  float any=ax/na;
	  float nb=sqrt(bx*bx+by*by); if (nb<1e-6) nb=1e-6;
	  float bnx=by/nb;
	  float bny=-bx/nb;
	  float x=(anx+bnx)/2;
	  float y=(any+bny)/2;
	  float norm=15;
	  PDF_set_text_pos(p,tabx[i]+x*norm-5,taby[i]+y*norm-5);
	}
	ostringstream os;
	os<<model[i].getResId().getResNo();
	PDF_show(p,os.str().c_str());
      }
    }  
  
  }
  else {
    
    for(int i=0;i<n;i++) {
      fullColor c=white;
      
      ostringstream os;
      os<<model[i];
      string s(os.str());

      if (tabc!=NULL)
	if (tabc->nodes.find(s)!=tabc->nodes.end())
	  c=tabc->nodes.find(s)->second;

      PDF_setrgbcolor(p,c.br,c.bg,c.bb);
      PDF_circle(p,tabx[i],taby[i],2);
      PDF_fill(p); 
      PDF_setrgbcolor(p,c.r,c.g,c.b);
      PDF_circle(p,tabx[i],taby[i],2);
      PDF_stroke(p);
      int font=PDF_findfont(p,"Helvetica-Bold","host",0);
      PDF_setfont(p,font,12);
      if ((value!=0)&&!(i%value)) {
	if (i==0)
	  PDF_set_text_pos(p,tabx[i]-15,taby[i]);      
	else {
	  float ax=(tabx[i]-tabx[i-1]);
	  float ay=(taby[i]-taby[i-1]);
	  float bx=(tabx[i]-tabx[i+1]);
	  float by=(taby[i]-taby[i+1]);
	  float na=sqrt(ax*ax+ay*ay); if (na<1e-6) na=1e-6;
	  float anx=-ay/na;
	  float any=ax/na;
	  float nb=sqrt(bx*bx+by*by); if (nb<1e-6) nb=1e-6;
	  float bnx=by/nb;
	  float bny=-bx/nb;
	  float x=(anx+bnx)/2;
	  float y=(any+bny)/2;
	  float norm=15;
	  PDF_set_text_pos(p,tabx[i]+x*norm-5,taby[i]+y*norm-5);
	}
	ostringstream os;	
	os<<model[i].getResId().getResNo();
	PDF_show(p,os.str().c_str());
      }
    }  
  }
}


bool 
isLinkedStrict(pair <int,int> p ,pair <int,int> q) {

  if (((p.first<q.first)&&(q.first<p.second)&&(p.second<q.second))
      ||((q.first<p.first)&&(p.first<q.second)&&(q.second<p.second)))
    return(true);
  
  return(false);

}


bool 
isLinked(pair <int,int> p ,pair <int,int> q) {

  if (((p.first<=q.first)&&(q.first<=p.second)&&(p.second<=q.second))
      ||((q.first<=p.first)&&(p.first<=q.second)&&(q.second<=p.second)))
    return(true);
  
  return(false);

}

void print_clique(set_t s,graph_t *g) {
	int i;

	printf("size=%d, weight=%d:  ",set_size(s),graph_subgraph_weight(g,s));
	for (i=0; i<SET_MAX_SIZE(s); i++) {
		if (SET_CONTAINS(s,i)) {
				printf(" %d",i);
		}
	}
	printf("\n");
	return;
}

boolean print_clique_func(set_t s,graph_t *g,clique_options *opts) {
	print_clique(s,g);
	return TRUE;
}

void
recherche_secondaire(GraphModel & model, set < pair < int, int > > & stable) {
  
  set < pair < int,int > > paire;
  GraphModel::iterator it;
  
  set < int > pris;
  
  stable.erase(stable.begin(),stable.end());
  
  for (it = model.begin (); model.end () != it; ++it)
    {
      Residue &ref = *it;
      list< Residue* > neighboors = model.neighborhood (&ref);
      list< Residue* >::iterator rit; 
      
      for (rit = neighboors.begin (); neighboors.end () != rit; ++rit)
	{
	  
	  Residue &res = **rit;
	  Relation &rel = *(model.getEdge (&ref, &res));
	  
	  // recuperation des numeros des noeuds...
	  
	  int n1=model.find(ref.getResId())-model.begin()+1;
	  int n2=model.find(res.getResId())-model.begin()+1;
	  
	//   if ((rel.isPairing())&&(pris.find(n1)==pris.end())&&(pris.find(n2)==pris.end())) {
// 	    paire.insert(make_pair(min(n1,n2),max(n1,n2)));
// 	    pris.insert(n1);
// 	    pris.insert(n2);
// 	  }
	  
	  if (rel.isPairing()) {
	    paire.insert(make_pair(min(n1,n2),max(n1,n2)));
	  }
	  

	}
    }
  
  pris.erase(pris.begin(),pris.end());
  
  
  // creation du graphe de compatibilite
  map < pair <int,int> ,set < pair < int,int > > > liste;
  
  if (paire.size()!=0) {
    
    graph_t * g=graph_new(paire.size());
    
    for(unsigned int i=0;i!=g->n;++i)
      g->weights[i]=1;
    
    int p=0;
    int q=0;
    int r=0;
    int t=0;
    for(set < pair < int, int > >::iterator i=paire.begin();i!=paire.end();++i,++p) {
      q=0;
      for(set < pair < int, int > >::iterator j=paire.begin();j!=paire.end();++j,++q)
	if (isLinked(*i,*j)) {
	  liste[*i].insert(*j);
	}
	else {
	  if (p!=q) {
	    GRAPH_ADD_EDGE(g,p,q);
	    t++;
	  }
	}
    }
    
    // recherche de stable
    static int min_weight=0;
    static int max_weight=0;
    static boolean maximal=FALSE;
    clique_options * opts;
    opts=(clique_options *)malloc(sizeof(clique_options));
    opts->time_function=NULL;
    opts->output=stderr;
    opts->reorder_function=reorder_by_default;
    opts->reorder_map=NULL;
    opts->user_function=print_clique_func;
    opts->user_data=NULL;
    opts->clique_list=NULL;
    opts->clique_list_length=0;
    
    
    set_t s=clique_unweighted_find_single(g,min_weight,max_weight,maximal,opts);
    
    for(set < pair < int, int > >::iterator i=paire.begin();i!=paire.end();++i,++r)
      if (SET_CONTAINS(s,r))
	stable.insert(*i);
  }
}

int
main (int argc, char* argv[])
{

  // read arguments
  read_options (argc, argv);

  if (argc<=1) {    usage ();help ();exit (EXIT_SUCCESS);  }
  
  izfPdbstream infile;

  if (inputFile!=0)
    infile.open(inputFile);
  else {
    cerr<< " Error: needs a PDB file"<<endl;
    return EXIT_FAILURE;
    }

  GraphModelFM gfm;
  Molecule molecule(&gfm);

  infile>> molecule;
  infile.close();

  PDF *p = PDF_new();
  
  if (outputFile!=0) {
    if (PDF_open_file(p,outputFile)==-1) {
      cerr<< " Error: cannot open PDF file " <<outputFile<<endl;
      return EXIT_FAILURE;
    }
  }
  else {
    cerr<< " Error: needs a PDF file, received: " <<outputFile<<endl;
    return EXIT_FAILURE;
  }
    
  bool page_open = false;
  int font;
  int cpt=0;

  int margin_x=50;
  int margin_y=50;

  if (! molecule.empty ()) {
    Molecule::iterator molIt;
    int m=molecule.size();
    
    if (sorted) {
      multiset <AbstractModel *,comp_model> mol_set;    
      for (molIt = molecule.begin (); molecule.end () != molIt; ++molIt) {
	GraphModel * model = (GraphModel *)((*molIt).clone());
	if (keeprna)
	  model->keepNucleicAcid();
	
	if (!type_annotate)
	  model->annotate();  
	else {
	  unsigned char t=0;
	  if (type_str.find('A')!=string::npos)
	    t|=Relation::adjacent_mask;
	  if (type_str.find('P')!=string::npos)
	    t|=Relation::pairing_mask;
	  if (type_str.find('S')!=string::npos)
	    t|=Relation::stacking_mask;
	  if (type_str.find('B')!=string::npos)
	    t|=Relation::bhbond_mask;
	  model->annotate(t);
	}
	mol_set.insert(model);
      }
      molecule.clear();
      for(set <AbstractModel *,comp_model>:: iterator i=mol_set.begin();i!=mol_set.end();++i)
	molecule.insert(*i);
    }

    for (molIt = molecule.begin (); molecule.end () != molIt; ++molIt) {
      GraphModel &model = (GraphModel&) *molIt;
      
      if (!sorted) {
	
	// on perd toutes les bases modifiees avec la ligne suivante...
	if (keeprna)
	  model.keepNucleicAcid();
	
	if (!type_annotate)
	  model.annotate();  
	else {
	  unsigned char t=0;
	  if (type_str.find('A')!=string::npos)
	    t|=Relation::adjacent_mask;
	  if (type_str.find('P')!=string::npos)
	    t|=Relation::pairing_mask;
	  if (type_str.find('S')!=string::npos)
	    t|=Relation::stacking_mask;
	  if (type_str.find('B')!=string::npos)
	    t|=Relation::bhbond_mask;
	  model.annotate(t);
	}
      }

      if (res_ordre)
	model.sort();

      int n=model.size();
      
      int r=50;

      vector <float> tabx;
      vector <float> taby;
      set < pair <int, int> > stable;

      // CALCUL des coordonnees des noeuds
      
      if (secondaire)
	recherche_secondaire(model,stable);

      if (coordFile==0) {
	
	if (naview_coord==0) {

	  for(int i=0;i<=n;i++) {
	    tabx.push_back(r*(1+cos(Pi+Pi/n-2*Pi*i/n)));
	    taby.push_back(r*(1+sin(Pi+Pi/n-2*Pi*i/n)));
	  }
	}
	else {   // calcul des coordonnees avec l'algo de naview
	  short table_paire[n+1];
	  float coordX[n];
	  float coordY[n];
	  table_paire[0]=n;
	  
	  for(int i=1;i<=n;i++)
	    table_paire[i]=0;
	  
	  // il faut que ce soit une structure secondaire !
	  if (!secondaire)
	    recherche_secondaire(model,stable);

	  for(set < pair <int, int> >::iterator i=stable.begin();i!=stable.end();++i)
	    {
	      table_paire[i->first]=i->second;
	      table_paire[i->second]=i->first;
	    }

	  naview_xy_coordinates(table_paire,coordX,coordY);
	  
	  float max=coordY[0];

	  for(int i=1;i<n;i++)
	    if (max<coordY[i])
	      max=coordY[i];

	  for(int i=0;i<n;i++) {
	    tabx.push_back(coordX[i]);
	    taby.push_back(max-coordY[i]);
	  }
	  tabx.push_back(coordX[0]);
	  taby.push_back(coordY[0]);
	}

      }
      else
	{  // on va lire dans un fichier
	  ifstream tmp(coordFile);

	  if (!tmp.fail()) {
	    
	    for(int i=0;i<n;i++) {
	      float x=0,y=0;
	      if (!(tmp>>x>>y)) {
		cerr << "Warning: coordinate file ended at residue " << i << "/" << n << endl;
		x = (i? tabx[i-1] : 0);
		y = (i? taby[i-1] : 0);
	      }
	      if (scale==0.0) {
		tabx.push_back(x);
		taby.push_back(y);
	      }
	      else {
		tabx.push_back(x*scale);
		taby.push_back(y*scale);
	      }

	    }
	    tabx.push_back(tabx[0]);
	    taby.push_back(taby[0]);
	  }
	  
	}

      // calcul de la taille de la page PDF
      if (!page_size) {
	  float max_x=0;
	  float min_x=0;
	  float max_y=0;
	  float min_y=0;
	
	   for(int i=0;i<n;i++) {
	      float x,y;
	      x=tabx[i];
	      y=taby[i];

	      if (i==0) {
		min_x=max_x=x;
		min_y=max_y=y;
	      }
	      if (max_x<x)
		max_x=x;
	      if (min_x>x)
		min_x=x;
	      if (max_y<y)
		max_y=y;
	      if (min_y>y)
		min_y=y;
	    }

	    for(int i=0;i<n;i++) {
	      tabx[i]-=min_x-margin_x;
	      taby[i]-=min_y-margin_y;
	    }
	    
	    
	    if (adjust_size) {
	      page_width=(float)(max_x-min_x+3*margin_x);
	      page_height=(float)(max_y-min_y+3*margin_y);
	    }
      }

      if (!page_open) {

	  PDF_set_info(p,"Creator","pdb2pdf");
	  PDF_set_info(p,"Author","rivierer");
	  PDF_set_info(p,"Title","RNA graph");
	  PDF_begin_page(p,(float)page_width,(float)page_height);
  	  
	  font=PDF_findfont(p,"Helvetica-Bold","host",0);
	  PDF_setfont(p,font,12);
	  if (extended) {
	    ostringstream os;
	    os<<"("<<outputFile<<")";
	    
	    PDF_set_text_pos(p,20,20);
	    
	    PDF_show(p,(os.str()).c_str());
	  }

	  PDF_translate(p,390,-120);
	  PDF_scale(p,1,1);

	  page_open=true;
      }

      if ((cpt++%4)==0) {
	PDF_translate(p,-3*120,120);
      }
      else
	{
	  PDF_translate(p,120,0);
	}
      
      ostringstream os;
      os<<"("<<cpt<<")";
      
      PDF_set_text_pos(p,35,35);
      if (m>1)
	PDF_show(p,(os.str()).c_str());

      PDF_setlinejoin(p,1);
      PDF_setdash(p,0,0);
      
      tabColor * tabc=NULL;
      tabColor tabc_tmp;

      if (colorFile!=0) {
	tabc_tmp=getColors(colorFile);
	tabc=&tabc_tmp;
      }
      //   else
      //{
      //tabc_tmp=randomColors(model);
      //tabc=&tabc_tmp;
      //}

      // dessine le model !
      if (secondaire) 
	PDF_drawModel_secondaire(p,model,tabx,taby,stable,tabc);
      else
	PDF_drawModel(p,model,tabx,taby,tabc);

      // commentaires traites ici pour le numero de model
      if (comments) {        
	PDF_set_parameter(p,"usercoordinates","true");
	model.reannotate();
	for(int i=0;i<n;i++) {  	    
	  ostringstream os;      
	  list< Residue* > neighboors = model.neighborhood (&(model[i]));

	  os<<" contents {";
	  os<<"List of relations for "<<model[i]<<":\n";
	  for(list<Residue *>::iterator j=neighboors.begin();j!=neighboors.end();++j)
	    os<<model.getEdge(&(model[i]),*j)<<"\n";
	  os<<"} display hidden opacity 0 linewidth 0 title {"<<pdbfile<<"\nModel : "<<cpt<<"}";
	  PDF_create_annotation(p,tabx[i]-4,taby[i]-4,tabx[i]+4,taby[i]+4,"circle",os.str().c_str());
	}
      }


      if (!(cpt%24)) {
	if (cpt!=m) {
	  PDF_end_page(p);
	  PDF_begin_page(p,(float)page_width,(float)page_height);
	  PDF_setfont(p,font,12);
	  PDF_translate(p,390,-120);
	}
      }
    }
  }
  
    PDF_end_page(p);
  
  PDF_close(p);
  PDF_delete(p);
  
  return EXIT_SUCCESS;
  
}
