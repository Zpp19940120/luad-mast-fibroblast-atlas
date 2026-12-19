#include <zlib.h>
#include <io.h>
#include <fcntl.h>
#include <vector>
#include <string>
#include <fstream>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
using namespace std;
inline int val(char *&p){ int n=0;while(*p==' '||*p=='\t')++p;while(*p>='0'&&*p<='9'){n=n*10+*p-'0';p++;}return n;}
int main(){
 _setmode(_fileno(stdin),_O_BINARY);
 gzFile in=gzdopen(0,"rb"); if(!in)return 1;
 gzbuffer(in,1<<20); char tmp[512];
 do{ if(!gzgets(in,tmp,512))return 2;}while(tmp[0]=='%');
 long long nrow,ncol,total;
 if(sscanf(tmp,"%lld%lld%lld",&nrow,&ncol,&total)!=3 || nrow!=1254749 || ncol!=31831 || total!=2010550708LL) return 3;
 ifstream rr("index.tsv");int id;vector<int> sel(nrow+1,0);int n=0;while(rr>>id)sel[id]=++n; if(!n)return 4;
 FILE* g=fopen("gene.bin","wb"); FILE* v=fopen("value.bin","wb"); FILE* j=fopen("ptr.bin","wb");
 const int size=1<<22;vector<char> block(size+1024);vector<int> nn(n+1,0);
 long long lines=0;int rest=0,prev=0,offset=0;
 while(true){
  int k=gzread(in,block.data()+rest,size);if(k<0)return 5;if(k==0)break;
  char *p=block.data(),*end=p+k+rest,*cut=end;
  while(cut>p&&cut[-1]!='\n')cut--; if(cut==p||end-cut>512)return 6;
  char *last=cut-2;while(last>p&&last[-1]!='\n')last--; int lastid=atoi(last);
  if(lastid<prev||lastid>nrow)return 7;
  bool useful=false;
  for(int a=prev;a<=lastid;a++){if(sel[a]){useful=true;break;}}
  if(!useful){lines+=count(p,cut,'\n');}
  else{
    while(p<cut){
     char *e=(char*)memchr(p,'\n',cut-p);int i=val(p);
     if(i<prev||i>nrow)return 8;prev=i;
     if(sel[i]){
      int col=val(p)-1; char *after; double x=strtod(p,&after);int countval=(int)x;
      if(col<0||col>=ncol||countval<1||x!=countval||after>e)return 9;
      fwrite(&col,4,1,g);fwrite(&countval,4,1,v);nn[sel[i]]++;offset++;
     }
     p=e+1;lines++;
    }
  }
  prev=lastid;rest=end-cut;memmove(block.data(),cut,rest);
 }
 int eof=gzeof(in),crc=gzclose(in);
 for(int q=1;q<=n;q++){if(!nn[q])return 10;nn[q]+=nn[q-1];}
 fwrite(nn.data(),4,n+1,j);fclose(g);fclose(v);fclose(j);
 fprintf(stderr,"cells=%d entries=%d lines=%lld crc=%d eof=%d\n",n,offset,lines,crc,eof);
 return (eof && crc==Z_OK && !rest && lines==total && n>0)?0:11;
}
