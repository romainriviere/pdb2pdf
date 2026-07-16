//                              -*- Mode: C++ -*- 
// Gor.cc
// Copyright © 2006 Laboratoire de Bioinformatique Fonctionnelle et Structurale
//                  Université de Montréal.
// Author           : Sebastien Lemieux <s.lemieux@umontreal.ca>
// Created On       : Thu Jul 20 10:25:02 2006
// 

#include "Gor.h"

#include <cstring>
#include <sstream>

namespace nauty {
  #include "nauty22/gtools.h"
  #include "nauty22/naututil.h"
}
#include "macros.h"


const string Gor::sTypeNucleo ("ACGU");
const string Gor::sTypeRelation ("-PSLH>AR<");
const bool Gor::sSkipRelation[] = { true, false, false, false, false, false, true, true, true };

// - : No relation
// P : Pairing
// S : Stacking
// L/A : Linked (5p) / Adjacent (3p)
// H/R : Helix (5p) / Reverse-helix (3p)
// >/< : Linked-paired (5p) / Linked-paired (3p)
  

// LIFECYCLE ------------------------------------------------------------

Gor::Gor () {}

Gor::Gor (const Gor &o) 
  : mNodeColor (o.mNodeColor), mMatrix (o.mMatrix)  {}

Gor::~Gor ()  {}

// OPERATORS ------------------------------------------------------------

Gor &Gor::operator= (const Gor &o)
{
  if (this != &o) {
    mNodeColor = o.mNodeColor;
    mMatrix = o.mMatrix;
  }
  return *this;
}

// ACCESS ---------------------------------------------------------------

bool Gor::connect (int i, int j) const {
  return ((mMatrix.find(i) != mMatrix.end()) 
	  && (mMatrix.find(i)->second.find(j) != mMatrix.find(i)->second.end()) 
	  && ((mMatrix.find(i)->second.find(j)->second)>0));
}

void Gor::del_link(int i,int j) {
  if (connect(i,j)) {
      mMatrix[i].erase(mMatrix[i].find(j));
  }
}
    


void Gor::add_link (int i,int j,int color) {
  if ((color != 0) && (color <= int (sTypeRelation.size ())))
    mMatrix[i][j] = color;
  else {
    if (color ==0) {
      del_link(i,j);
      return;
    } 
    cerr << "Pas de couleur numero " << color << " parmi " << sTypeRelation << endl;
    abort ();
  }
}

int Gor::get_link (int i, int j) const {
  if (connect (i, j))  return (mMatrix.find(i)->second.find(j)->second);
  else return 0;
}
  
void Gor::set_node (int i, int color) {
  if (color < int (sTypeNucleo.size () + sTypeRelation.size ()))  mNodeColor[i] = color;
  else {
    cerr << "Pas de couleur numero " << color << " parmi " << sTypeNucleo << " ou " 
	 << sTypeRelation << endl;
    abort ();
  }
}

set< int > Gor::get_neighbors (int i) {
  set < int > s;
  
  if (!exists (i))
    return set< int > ();
  
  for(map< int, int >::iterator t = mMatrix[i].begin (); t != mMatrix[i].end (); ++t)
    s.insert (t->first);
  
  return s;
}


// METHODS --------------------------------------------------------------

void Gor::clear () {
  mNodeColor.clear ();
  mMatrix.clear ();
}


void Gor::aux_isubgraphs (set< int > c, set< int > exclude, int min_order, int max_order,
			  set< set< int > > &out) {
  if (int (c.size ()) >= min_order) out.insert (c);
  if (int (c.size ()) == max_order) return;
  
  // Collects the non-excluded neighbors of c
  set< int > neighbors;
  for (set< int >::iterator i = c.begin (); i != c.end (); ++i) {
    for (map< int, int >::iterator j = mMatrix[*i].begin (); 
	 j != mMatrix[*i].end (); ++j)
      if (c.find (j->first) == c.end () &&
	  exclude.find (j->first) == exclude.end ())
	neighbors.insert (j->first);
  }
  // Create the extended subgraph and recurse on them
  for (set< int >::iterator i = neighbors.begin (); i != neighbors.end (); ++i) {
    set< int > new_c = c;
    new_c.insert (*i);
    aux_isubgraphs (new_c, exclude, min_order, max_order, out);
    exclude.insert (*i);
  }
}

set< set< int > > Gor::isubgraphs (set< int > c, int min_order, int max_order) {
  set< set< int > > s;
  set< int > exclude;
  if (c.empty ()) {
    for (unsigned int i = 0;i < mNodeColor.size (); ++i) {
      c.clear ();
      c.insert (i);
      aux_isubgraphs (c, exclude, min_order, max_order, s);
    }
  }
  else
    aux_isubgraphs (c, exclude, min_order, max_order, s);
  
  return s;
}

void Gor::subdigraph2string (set< set< int > > &sub_set, int max_order, vector< char* > *out) {
  
  int max_n = max_order + max_order * max_order;  // Nb. of real nodes + nb. of edge-color nodes
  int max_m = (max_n + WORDSIZE - 1) / WORDSIZE;

  nauty::graph *g_nauty = new nauty::graph[ max_m * max_n ];
  nauty::graph *workg = new nauty::graph[ max_m * max_n ];
  nauty::graph *canong = new nauty::graph[ max_m * max_n ];
  int *lab = new int[ max_n ];
  int *ptn = new int[ max_n ];;
  nauty::permutation *perm = new nauty::permutation[ max_n ];
  int *orbits = new int[ max_n ];

  MYDEFAULTOPTIONS(options);
  nauty::statsblk(stats);
  nauty::setword workspace[100];

  nauty::set *gv = NULL;

  int ncn = sTypeNucleo.size ();    // nb. couleur noeuds
  int nce = sTypeRelation.size ();  // nb. couleur edges


  for (set< set< int > >::iterator sub = sub_set.begin (); sub != sub_set.end (); ++sub) {


    Gor sub_gor = extract_isubgraph (*sub);


    int n_nauty = sub_gor.size ();
    int m_nauty = (n_nauty + WORDSIZE - 1) / WORDSIZE;
    
    options.writeautoms = FALSE;
    options.digraph = TRUE;
    options.getcanon = TRUE;
    options.defaultptn = FALSE;  // on va gerer les couleurs nous meme

    nauty::nauty_check (WORDSIZE, m_nauty, n_nauty, NAUTYVERSIONID);

    // necessaire???
    for (int i = 0; i < n_nauty; ++i)  perm[i] = i;
    
    for (unsigned int i = 0; i < sub_gor.size (); ++i) {
      gv = MYGRAPHROW(g_nauty,i,m_nauty);
      MYEMPTYSET(gv,m_nauty);     // met des zeros presque partout!!! :)
      map< int, int > &neigh = sub_gor.mMatrix[i];
      for (map< int, int >::iterator j = neigh.begin (); j != neigh.end (); ++j) {
	MYADDELEMENT(gv,j->first);
      }
    }

    // creepy, new and improved!
    for (unsigned int i = 0; i < sub_gor.size (); ++i) {
      int current_color = sub_gor.mNodeColor[i];
      lab[i] = i;
      ptn[i] = 1;
      if (i + 1 >= sub_gor.size () || current_color != sub_gor.mNodeColor[i + 1]) ptn[i] = 0;
    }

    // Prepares the string to write into
    int max_length = ncn * 5 + nce * 5 + n_nauty * n_nauty + 1;
    char *buffer = new char[max_length];
    char *ptr = buffer;
    bool high_toggle = false;

    // Writes the node-color count part of the graph
    int k = 0;
    for (int i = 0; i < ncn + nce; ++i) 
      if (i < ncn || !sSkipRelation[i - ncn]) {
	int count = 0;
	while (sub_gor.mNodeColor[k] == i) {
	  count++;
	  k++;
	}
	ptr = write_int_fast (ptr, count, high_toggle = !high_toggle);
      }

    // Computes canonical permutation
    nauty::nauty (g_nauty, lab, ptn, NULL, orbits, &options, &stats, workspace, 100, m_nauty, n_nauty, canong);

    int count_zero = 0;
    for (int i = 0; i < n_nauty; i++)   {
      gv = MYGRAPHROW(canong,i,m_nauty);
      for(int j=0;j<n_nauty;j++) 
	if MYISELEMENT(gv,j) {
	  ptr = write_int_fast (ptr, count_zero, high_toggle = !high_toggle);
	  count_zero = 0;
	} else {
	  count_zero++;
	}
    }
    
    *ptr = '\0';
    char *buffer2 = new char[std::strlen (buffer) + 1];
    std::strcpy (buffer2, buffer);
    delete[] buffer;
    out->push_back (buffer2);
  }

  delete[] g_nauty;
  delete[] canong;
  delete[] workg;
  delete[] lab;
  delete[] ptn;
  delete[] perm;
  delete[] orbits;
}


Gor Gor::extract_isubgraph (const set< int > &sub) {
  // as a special requirement, the nodes will be sorted by color
  Gor r;
  map< int, int > convert;

  {
    vector< int > *table = new vector< int >[sTypeNucleo.size ()];
    for (set< int >::iterator i = sub.begin (); i != sub.end (); ++i) 
      if (mNodeColor.find(*i)!=mNodeColor.end()) {
	table[mNodeColor[*i]].push_back (*i);
      }
    //  else 
    //	cerr<<"noeud du sous graphe non present dans le graphe : "<<*i<<endl;

    int k = 0;
    for (unsigned int i = 0; i < sTypeNucleo.size (); ++i) {
      for (unsigned int j = 0; j < table[i].size (); ++j) {
	r.set_node (k, mNodeColor[table[i][j]]);
	convert[table[i][j]] = k++;
      }
    }

    delete[] table;  table = NULL;
  }

  // Add the edges, using convert translation table.
  {
    vector< pair< int, int > > *table = new vector< pair< int, int > >[sTypeRelation.size ()];
    
    for (set< int >::iterator i = sub.begin (); i != sub.end (); ++i) {
      if (mMatrix.find(*i)!=mMatrix.end()) {
	map< int, int > &neigh = mMatrix[*i];
	for (map< int, int >::iterator j = neigh.begin (); j != neigh.end (); ++j) {
	  if (sub.find (j->first) != sub.end () && !sSkipRelation[j->second]) {
	    table[j->second].push_back (make_pair (convert[*i], convert[j->first]));
	  }
	}
      }
    }

    int k = r.mNodeColor.size ();
    for (unsigned int i = 0; i < sTypeRelation.size (); ++i) {
      for (unsigned int j = 0; j < table[i].size (); ++j) {
	int a = table[i][j].first;
	int b = table[i][j].second;
	int color = sTypeNucleo.size () + i;
	r.set_node (k, color);
	r.add_link (a, k, i);
	r.add_link (k, b, i);
	k++;
      }
    }

    delete[] table;  table = NULL;
  }

  return r;
}



char *Gor::write_int_fast (char *ptr, int d, bool high) {
  int base = 13;
  char zero = 'a';

  do {
    int m = d % base;
    if (high) m += base;
    *(ptr++) = zero + m;
    d = (d - m) / base;
  } while (d > 0);
  return ptr;
}


// I/O  -----------------------------------------------------------------

ostream &Gor::output (ostream &out) const
{
  // for (map< int, int >::const_iterator i = mNodeColor.begin (); i != mNodeColor.end (); ++i) {
//     if (i->second < int (sTypeNucleo.size ()))  out << i->first << ": " << sTypeNucleo[i->second] << endl;
//     else  out << i->first << ": " << sTypeRelation[i->second - int (sTypeNucleo.size ())] << endl;
//   }
//   out << endl;
  
//   for (map< int, map< int, int > >::const_iterator i = mMatrix.begin (); i != mMatrix.end (); ++i) {
//     out << i->first << ": ";
//     for (map< int, int >::const_iterator j = i->second.begin (); j != i->second.end (); ++j) {
//       if (j != i->second.begin ()) out << ", ";
//       out << j->first << " (" << sTypeRelation[j->second] << ")";
//     }
//     out << endl;
//   }

  for(unsigned int i=0;i<mNodeColor.size();++i) {
    for(unsigned int j=0;j<i;++j) {
      out<<" ";
    }
    int r=mNodeColor.find(i)->second;
    if ((r>=(int)0)&&(r<(int)sTypeNucleo.size()))
      out<<sTypeNucleo[r];

    for(unsigned int j=i+1;j<mNodeColor.size();++j) {
      int r=get_link(i,j);
      if ((r>=(int)0)&&(r<(int)sTypeRelation.size()))
	out<<sTypeRelation[r];
      else out<<"#";
    }
    out<<endl;
  }

  return out;
}

istream &Gor::input (istream &in)
{
  /* EN COURS */

  char c;
  int cpt=0;
  int ligne=0;

  mNodeColor[0]=sTypeNucleo.find(c);
  
  do {
    cpt=0;
    in>>c;
    while(c!='\n') {
      add_link(ligne,cpt,sTypeRelation.find(c));
      cpt++;
      in>>c;
    }
    for(int i=0;i<ligne;i++)
      in>>c;
    ligne++;
  }
  while (ligne==cpt);

  return in;
}

ostream &operator<< (ostream &out, const Gor &o)
{
  return o.output (out);
}

istream &operator>> (istream &in, Gor &o)
{
  return o.input( in );
}

