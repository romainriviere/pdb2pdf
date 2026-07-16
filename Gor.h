//                              -*- Mode: C++ -*- 
// Gor.h
// Copyright © 2006 Laboratoire de Bioinformatique Fonctionnelle et Structurale
//                  Université de Montréal.
// Author           : Sebastien Lemieux <s.lemieux@umontreal.ca>
// Created On       : Thu Jul 20 10:25:02 2006
// 

#ifndef __Gor_h_
#define __Gor_h_

#include <iostream>
#include <map>
#include <vector>
#include <set>
using namespace std;

class Gor 
{
  map< int, int > mNodeColor;
  map< int, map< int, int > > mMatrix;

public:

  static const string sTypeNucleo;
  static const string sTypeRelation;
  static const bool sSkipRelation[];

  // LIFECYCLE ------------------------------------------------------------

  Gor ();
  Gor (const Gor &o);
  ~Gor ();

  // OPERATORS ------------------------------------------------------------

  Gor &operator= (const Gor &o);

  // ACCESS ---------------------------------------------------------------

  int nodeColor (char c) { return sTypeNucleo.find (c); }
  int relationColor (char c) { return sTypeRelation.find (c); }
  unsigned int size () { return mNodeColor.size (); }

  bool connect (int i, int j) const;

  void add_link (int i, int j, int color);
  void del_link(int i, int j);
  int get_link(int i, int j) const;

  void set_node(int i,int color);
  int get_node (int i)  { return mNodeColor[i]; }
  //void del_node (int i)  { mNodeColor.erase (i); }
 
  set< int > get_neighbors (int i);
    
  // METHODS --------------------------------------------------------------

  void clear ();
  set< set< int > > isubgraphs (set< int > c, int min_order, int max_order);
  void subdigraph2string (set< set< int > > &sub_set, int max_order, vector< char* > *out);
  Gor extract_isubgraph (const set< int > &sub);
  
  // I/O  -----------------------------------------------------------------
  
  ostream &output (ostream &out) const;
  istream &input (istream &in);
  
  
  // PRIVATE METHODS ------------------------------------------------------
private:
  
  bool exists (int i)  { return (mMatrix.find (i) != mMatrix.end ()); }
  void aux_isubgraphs (set< int > c, set< int > exclude, int min_order, int max_order,
		       set< set< int > > &out);

  char *write_int_fast (char *ptr, int d, bool high);
  
};

ostream &operator<< (ostream &out, const Gor &o);
istream &operator>> (istream &in, Gor &o);

#endif
