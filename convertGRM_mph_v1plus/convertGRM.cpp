// STD include
#include <string.h>
#include <math.h>
#include <cstdio>
#include <string>
#include <iostream>
#include <sstream>
#include <fstream>
#include <cstdlib>
#include <vector>

using namespace std;

// Eigen include
#include "Eigen/Dense"
using namespace Eigen;


int main(int argc, char *argv[]){
  int i,j;
  string sw;
  
  if(argc==1){
    cerr<<"\tArguments must be specified. Type --help for more details."<<endl;
    exit(1);
  }
  
  // Read arguments
  sw = argv[1];
  if (sw == "--help"){
    cerr<<"\t--grm     : Prefix for genetic relationship matrices (GRM)."<<endl;
    cerr<<"\t--out     : Specify prefix for output GRM."<<endl;
    exit(1);
  }else{
    if (argc == 1) {
      cerr<<"\tArguments must be specified. Type --help for more details."<<endl;
      exit(1);
    }
  }
  
  string grmBinFile;
  string grmIdFile;
  
  string grmInPrefix    = "";
  string grmOutPrefix = "";

  for(i = 1; i<argc;i++){
    sw = argv[i];
    if (sw == "--grm"){
      grmInPrefix = argv[i + 1];
    }
    if (sw == "--out"){
      grmOutPrefix = argv[i + 1];
    }
  }
  

  string line = "";
  int N       =  0;
  grmIdFile   = grmInPrefix+".grm.id";
  ifstream idStream;
  idStream.open(grmIdFile.c_str());

  // write standard GRM, AA, C, Cplus, AM 

  string fid, iid;
  string grmOutIdFile = grmOutPrefix+".grm.iid";
  string grmOutIdFile_aa = grmOutPrefix+".aa.grm.iid";
  string grmOutIdFile_c = grmOutPrefix+".c.grm.iid";
  string grmOutIdFile_cplus = grmOutPrefix+".cplus.grm.iid";
  string grmOutIdFile_am = grmOutPrefix+".am.grm.iid";

  ofstream fileId(grmOutIdFile.c_str());
  ofstream fileId_aa(grmOutIdFile.c_str());
  ofstream fileId_c(grmOutIdFile.c_str());
  ofstream fileId_cplus(grmOutIdFile.c_str());
  ofstream fileId_am(grmOutIdFile.c_str());

  while(idStream){
     getline(idStream,line);
     if(line!=""){
        stringstream ss;
        ss << line;
        ss >> fid;
	ss >> iid;
	fileId<<iid<<endl;
	fileId_aa<<iid<<endl;
	fileId_c<<iid<<endl;
	fileId_cplus<<iid<<endl;
	fileId_am<<iid<<endl;
        N++;
     }
   }
   idStream.close();
   fileId.close();
   fileId_aa.close();
   fileId_c.close();
   fileId_cplus.close();
   fileId_am.close();

   cout<<N<<" samples detected."<<endl;

  // Read GRM now
  MatrixXf GRM = MatrixXf::Zero(N,N);  
  int size = sizeof (float);
  grmBinFile = grmInPrefix+".grm.bin";
  ifstream binData(grmBinFile.c_str(), ios::in | ios::binary);
  if(!binData){
    cerr << "[readGRM] Error reading file "<<grmBinFile<<endl;
    exit(1);
  }
  
  cout << "Reading the GRM from [" + grmBinFile + "]." << endl;

  float Nf     = (float) N;
  float Npairs = Nf * (Nf + 1.) / 2.;
  float g_buf  = 0.0;
  double Mo    = 0.;
  double Mo2   = 0.;
  double Md    = 0.;
  double Md2   = 0.;
  for (i = 0; i < N; i++) {
    for (j = 0; j <= i; j++) {
      if (!(binData.read((char*) &g_buf, size))) throw ("\tError: the size of the [" + grmBinFile + "] file is incomplete?");
      GRM(i,j) = g_buf;
      //GRM(j,i) = GRM(i,j);
      if(j<i){
        Mo  += (double) g_buf;
        Mo2 += ((double) g_buf) * ((double) g_buf);
      }else{
        Md  += (double) g_buf;
        Md2 += ((double) g_buf) * ((double) g_buf);
      }
    }
  }
  

  Mo  = Mo  / Npairs;
  Mo2 = Mo2 / Npairs;
  Md  = Md  / N;
  Md2 = Md2 / N;
  double varOffDiag = Mo2 - Mo * Mo;
  double varDiag = Md2 - Md * Md;
    
  double Me = 2.0 / varOffDiag;
  cout<<"\nMean of diagonal elements: "<<Md<<".\n";
  cout<<"Mean of off-diagonal elements: "<<Mo<<".\n";
  cout<<"Variance of off-diagonal elements: "<<varOffDiag<<".\n";
  cout<<"Variance of diagonal elements: "<<varDiag<<".\n";
  cout<<"\nEstimated Me = "<<Me<<"."<<endl;
    
  binData.close();

  // Output GRM to MPH format
  float f_buf  = 0.;
  float sum2pq = 1.;
  
  string grmOutBinFile = grmOutPrefix + ".grm.bin";
  string grmOutBinFile_aa = grmOutPrefix + ".aa.grm.bin";
  string grmOutBinFile_c = grmOutPrefix + ".c.grm.bin";
  string grmOutBinFile_cplus = grmOutPrefix + ".cplus.grm.bin";
  string grmOutBinFile_am = grmOutPrefix + ".am.grm.bin";

  fstream A_Bin(grmOutBinFile.c_str(), ios::out | ios::binary);
  if (!A_Bin) throw ("Error: can not open the file [" + grmOutBinFile + "] to write.");
  A_Bin.write((char*) &N, sizeof(int));
  A_Bin.write((char*) &sum2pq, sizeof(float));

  fstream A_Bin_aa(grmOutBinFile_aa.c_str(), ios::out | ios::binary);
  if (!A_Bin_aa) throw ("Error: can not open the file [" + grmOutBinFile_aa+ "] to write.");
  A_Bin_aa.write((char*) &N, sizeof(int));
  A_Bin_aa.write((char*) &sum2pq, sizeof(float));

  fstream A_Bin_c(grmOutBinFile_c.c_str(), ios::out | ios::binary);
  if (!A_Bin_c) throw ("Error: can not open the file [" + grmOutBinFile_c+ "] to write.");
  A_Bin_c.write((char*) &N, sizeof(int));
  A_Bin_c.write((char*) &sum2pq, sizeof(float));

  fstream A_Bin_cplus(grmOutBinFile_cplus.c_str(), ios::out | ios::binary);
  if (!A_Bin_cplus) throw ("Error: can not open the file [" + grmOutBinFile_cplus+ "] to write.");
  A_Bin_cplus.write((char*) &N, sizeof(int));
  A_Bin_cplus.write((char*) &sum2pq, sizeof(float));

  fstream A_Bin_am(grmOutBinFile_am.c_str(), ios::out | ios::binary);
  if (!A_Bin_am) throw ("Error: can not open the file [" + grmOutBinFile_am+ "] to write.");
  A_Bin_am.write((char*) &N, sizeof(int));
  A_Bin_am.write((char*) &sum2pq, sizeof(float));


  for (i=0;i<N;i++){
    for (j=i;j<N;j++){

      // Standard A	    
      if(GRM(j,i)>=0.05){
        f_buf = GRM(j,i);
      }else{
        f_buf = 0.0;
      }
      A_Bin.write((char*) &f_buf, size);

      // AxA
      if(GRM(j,i)>=0.05){
        f_buf = GRM(j,i) * GRM(j,i);
      }else{
        f_buf = 0.0;
      }
      A_Bin_aa.write((char*) &f_buf, size);

      // C
      if(GRM(j,i)>=0.05){
        f_buf = 1.0;
      }else{
        f_buf = 0.0;
      }
      A_Bin_c.write((char*) &f_buf, size);

      // Cplus
      if(GRM(j,i)>=0.35){
        f_buf = 1.0;
      }else{
        f_buf = 0.0;
      }
      A_Bin_cplus.write((char*) &f_buf, size);

      // AM
      if(GRM(j,i)>=0.05){
        f_buf = GRM(j,i) * std::log( GRM(j,i) ) / std::log(0.5);
      }else{
        f_buf = 0.0;
      }
      A_Bin_am.write((char*) &f_buf, size);
    }
  }
  A_Bin.close();
  A_Bin_aa.close();
  A_Bin_c.close();
  A_Bin_cplus.close();
  A_Bin_am.close();
  cout << "GRM of " << N << " individuals has been saved in the file [" + grmOutBinFile + "] (in binary format)." << endl;

  return EXIT_SUCCESS;
}

