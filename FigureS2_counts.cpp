// Extract requested 1-based Matrix Market rows. gzread validates gzip CRC and size at EOF.
#include <zlib.h>
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <cstdlib>
#include <string>
#include <vector>
#include <io.h>
#include <fcntl.h>
using namespace std;
int main(){
 _setmode(0,_O_BINARY);
 gzFile a=gzdopen(0,"rb"); if(!a)return 2;
 gzbuffer(a,1024*1024);
 ifstream mr("rows.tsv");string line;
 vector<int> ids;
 while(getline(mr,line))ids.push_back(atoi(line.c_str()));
 if(ids.empty()||!is_sorted(ids.begin(),ids.end()))return 3;
 size_t j=0;
 const int bufsz=2<<20;
 vector<char> buf(bufsz+400);
 char *b=buf.data();
 do{if(!gzgets(a,b,256))return 4;}while(*b=='%');
 long long nrow,ncol,nn;
 if(sscanf(b,"%lld%lld%lld",&nrow,&ncol,&nn)!=3||nrow!=1254749||ncol!=31831||nn!=2010550708LL)return 5;
 long long seen=0,nout=0;
 FILE *out=fopen("selected.tsv","wb");int rem=0;
 while(true){
   int k=gzread(a,b+rem,bufsz);
   if(k<0){int err;fprintf(stderr,"bad data offset %lld : %s\n",(long long)gzoffset(a),gzerror(a,&err));return 7;}
   if(!k)break;
   int n=k+rem,cut=n;
   while(cut>0 && b[cut-1]!='\n')--cut;
   if(n-cut>300 || !cut)return 8;
   seen+=count(b,b+cut,'\n');
   int end=cut-2;
   while(end>0&&b[end-1]!='\n')--end;
   int last=atoi(b+end);
   if(j<ids.size() && last>=ids[j]){
    char *s=b;
    while(s<b+cut && j<ids.size()){
      int row=atoi(s);
      while(j<ids.size() && row>ids[j])++j;
      char *e=(char*)memchr(s,'\n',b+cut-s);
      if(j<ids.size() && row==ids[j]){
       int col;double val;
       char *af;
       strtol(s,&af,10);col=strtol(af,&af,10);val=strtod(af,nullptr);
       if(col<1||col>ncol||val<=0||val!=(int)val)return 9;
       fprintf(out,"%d\t%d\t%d\n",row,col,(int)val);nout++;
      }
      s=e+1;
    }
   }
   rem=n-cut;memmove(b,b+cut,rem);
 }
 int done=gzeof(a);int crc=gzclose(a);
 fclose(out);
 fprintf(stderr,"nonzeros=%lld selected_entries=%lld gzip_result=%d eof=%d\n",seen,nout,crc,done);
 return (crc==Z_OK && done && seen==nn && nout>0 && rem==0)?0:11;
}
