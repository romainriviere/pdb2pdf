#include <map>
#include <string>
#include <iostream>
#include "mccore/GraphModel.h"

using namespace mccore;
using namespace std;

typedef struct fullColor {
  float r,g,b;    //foreground color
  float br,bg,bb; //background color
  ostream &output (ostream &out) const;
  istream &input (istream &in);
} fullColor;

const static fullColor black={0,0,0,0,0,0};
const static fullColor fblack={0,0,0,0,0,0};
const static fullColor white={0,0,0,1,1,1};
const static fullColor red={1,0,0,1,1,1};
const static fullColor green={0,1,0,1,1,1};
const static fullColor blue={0,0,1,1,1,1};
const static fullColor fwhite={1,1,1,1,1,1};
const static fullColor fred={1,0,0,1,0,0};
const static fullColor fgreen={0,1,0,0,1,0};
const static fullColor fblue={0,0,1,0,0,1};

const static fullColor rgbw[4]={red,green,blue,white};
const static fullColor frgb[4]={fred,fgreen,fblue,fblack};

typedef struct tabColor {
  map <string,fullColor> nodes;
  map <pair<string,string>,fullColor> edges;
} tabColor;

tabColor randomColors(GraphModel & model);
tabColor getColors(const char* colorFile);
fullColor dupstroke(fullColor c);

ostream &operator<< (ostream &out, const fullColor &o);
istream &operator>> (istream &in, fullColor &o);
