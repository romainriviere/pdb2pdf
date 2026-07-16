#include "color.h"
#include <fstream>
#include <istream>
#include <sstream>

fullColor dupstroke(fullColor c) {

  fullColor tmp;

  tmp.br=(tmp.r=c.r);
  tmp.bg=(tmp.g=c.g);
  tmp.bb=(tmp.b=c.b);

  return tmp;
  
}


tabColor randomColors(GraphModel & model) {

  tabColor tabc;
  int n=model.size();

  for(int i=0;i<n;++i) {
    ostringstream os;
    os<<model[i];
    string s(os.str());
    tabc.nodes[s]=rgbw[rand()%4];
    //cout<<s<<" "<<tabc.nodes[s]<<endl;
  }

  for(int i=0;i<n;++i) {
    ostringstream os;
    os<<model[i];
    string s(os.str());
    for(int j=0;j<n;++j) {
      ostringstream os2;
      os2<<model[j];
      string t(os2.str());
      tabc.edges[make_pair(s,t)]=frgb[rand()%4];
      //cout<<s<<"<->"<<t<<" "<<tabc.edges[make_pair(s,t)]<<endl;
    }
  }
  
  return tabc;
}

tabColor getColors(const char* colorFile) {

  tabColor tabc;

  ifstream is(colorFile);
  string s;
  fullColor c;

  while(is>>s>>c) {
    int pos;
    if ((pos=s.find("<->"))==string::npos)
      tabc.nodes[s]=c;
    else
      {
	string a(s,0,pos);
	string b(s,pos+3,string::npos);
	tabc.edges[make_pair(a,b)]=c;
      }
  }

  return tabc;
}


ostream &fullColor::output (ostream &out) const
{
  out<<r<<":"<<g<<":"<<b<<":"<<br<<":"<<bg<<":"<<bb;
  return out;
}

istream &fullColor::input (istream &in)
{
  char c;
  in>>r>>c>>g>>c>>b>>c>>br>>c>>bg>>c>>bb;
  return in;
}

ostream &operator<< (ostream &out, const fullColor &o)
{
  return o.output (out);
}

istream &operator>> (istream &in, fullColor &o)
{
  return o.input( in );
}

