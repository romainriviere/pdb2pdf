#define MYFREES(p) free(p)
#define MYALLOCS(x,y) malloc((size_t)(x)*(size_t)(y))

#define MYDYNALLSTAT(type,name,name_sz) \
	static type *name; static size_t name_sz=0
#define MYDYNALLOC1(type,name,name_sz,sz,msg) \
 if ((size_t)(sz) > name_sz) \
 { if (name_sz) MYFREES(name); name_sz = (sz); \
 if ((name=(type*)MYALLOCS(sz,sizeof(type))) == NULL) {cerr<<msg<<endl;exit(0);}}


#define MYDYNALLOC2(type,name,name_sz,sz1,sz2,msg) \
 if ((size_t)(sz1)*(size_t)(sz2) > name_sz) \
 { name_sz = (size_t)(sz1)*(size_t)(sz2); \
 if ((name=(type*)MYALLOCS((sz1),(sz2)*sizeof(type))) == NULL) \
 {cerr<<msg<<endl;exit(0);}}
/* #define MYDYNALLOC2(type,name,name_sz,sz1,sz2,msg) \ */
/*  if ((size_t)(sz1)*(size_t)(sz2) > name_sz) \ */
/*  { if (name_sz) MYFREES(name); name_sz = (size_t)(sz1)*(size_t)(sz2); \ */
/*  if ((name=(type*)MYALLOCS((sz1),(sz2)*sizeof(type))) == NULL) \ */
/*  {cerr<<msg<<endl;exit(0);}} */



#define MYDYNFREE(name,name_sz) if (name_sz) {MYFREES(name); name_sz = 0;}

#define MYDEFAULTOPTIONS(options) nauty::optionblk options = \
 {0,FALSE,FALSE,FALSE,TRUE,FALSE,CONSOLWIDTH, \
  NULL,NULL,NULL,NULL,NULL,NULL,NULL,100,0,1,0,&nauty::dispatch_graph}

#define MYGRAPHROW(g,v,m) ((nauty::set*)(g) + (long)(v)*(long)(m))

#define MYEMPTYSET(setadd,m) \
    {nauty::setword *es; \
    for (es = (nauty::setword*)(setadd)+(m); --es >= (nauty::setword*)(setadd);) *es=0;}

#define MYADDELEMENT(setadd,pos)  ((setadd)[SETWD(pos)] |= nauty::BITT[SETBT(pos)])

#define MYISELEMENT(setadd,pos) (((setadd)[SETWD(pos)] & nauty::BITT[SETBT(pos)]) != 0)
