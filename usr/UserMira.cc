// -*- C++ -*-

#include "VEvent.hh"

#include <iostream>
#include <sstream>
#include <cmath>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <cstdint>
#include <iterator>

#include <UnpackerManager.hh>

#include "ConfMan.hh"
#include "DetectorID.hh"
#include "RMAnalyzer.hh"
#include "RootHelper.hh"
#include "HodoRawHit.hh"
#include "S2sLib.hh"
#include "RawData.hh"
#include "UserParamMan.hh"

namespace
{
using namespace root;
const auto qnan = TMath::QuietNaN();
auto& gUnpacker = hddaq::unpacker::GUnpacker::get_instance();
}

namespace
{
  constexpr int fitWidth = 250;
  constexpr int searchWidth = 10;

  constexpr int templateCenter = fitWidth + searchWidth;
  constexpr int templateSize = 2*templateCenter + 1;

  constexpr int nSigma = 21;

  constexpr double sigmaMin = 200;
  constexpr double sigmaStep = 1.0;

  std::vector<std::vector<int>> waveform;  
  
  double gaussianTemplate[nSigma][templateSize];

  double invG[nSigma][2 * searchWidth + 1];

  double ParabolicInterpolation(double qMinus, double qZero,
				double qPlus, double step){

    double denominator = qMinus - 2.0 * qZero + qPlus;

    if(denominator >= 0.0) return 0.0;

    double delta = 0.5 * step * (qMinus - qPlus) / denominator;

    if(!std::isfinite(delta) || std::abs(delta) > 0.5 * step) return 0.0;
    return delta;
  }
  
}

//_____________________________________________________________________________
struct Event
{
  Int_t runnum;
  Int_t evnum;
  Int_t spill;
  Int_t wave[12][2048];
  void clear()
    {
      runnum = -1;
      evnum = -1;
      spill = -1;
      for(int i=0; i<12; ++i){
	for(int j=0; j<2048; ++j){
	  wave[i][j] = -1;
	}
      }
    }
};

//_____________________________________________________________________________
namespace root
{
Event  event;
TH1   *h[MaxHist];
TTree *tree;
}

//_____________________________________________________________________________
Bool_t
ProcessingBegin()
{
  event.clear();  
  for (auto& trace: waveform){
    trace.clear();
  }
  waveform.resize(12);
  for(auto& trace: waveform){
    trace.reserve(2048);
  }
  for(int s = 0; s < nSigma; ++s){
    double sigma = sigmaMin + s*sigmaStep;

    for(int i=0; i<templateSize; ++i){
      double x = i - templateCenter;

      gaussianTemplate[s][i] = std::exp(-0.5*x*x/(sigma*sigma));
    }    
    
    for(int dt = -searchWidth; dt<=searchWidth; ++dt){
      double gg = 0.0;
      
      for(int i = -fitWidth; i <= fitWidth; ++i){
	double g = gaussianTemplate[s][templateCenter + i -dt];
	gg += g*g;
      }    
      
      invG[s][dt + searchWidth] = 1.0 /gg;
    }
  }

  return true;
}

//_____________________________________________________________________________
Bool_t
ProcessingNormal()
{
  event.runnum = gUnpacker.get_run_number();
  event.evnum  = gUnpacker.get_event_number();
  
  int device_id = gUnpacker.get_device_id("MIRA");
  int numofseg = gUnpacker.get_n_segment(device_id,0);
  int data_id = gUnpacker.get_data_id("MIRA","wave");
  //  std::cout<<"numofseg = "<<numofseg<<std::endl;

  int samples[12] = {};
  
  for(int seg=0; seg<numofseg; ++seg){
    samples[seg] = gUnpacker.get_entries(device_id,0,seg,0,data_id);
    if(samples[seg]>0){
      for(int s=0; s<samples[seg]; ++s ){
        int point = gUnpacker.get(device_id,0,seg,0,data_id,s);
	event.wave[seg][s] = point;	
	waveform[seg].push_back(point);
      }    
    }
  }

  /// wave form analyzer ///
  for(int seg=0; seg<numofseg; ++seg){
    if(samples[seg]=0) continue;
    const auto& trace = waveform[seg];
    const int nSamples = static_cast<int>(trace.size());

    constexpr int nBaseline = 200;

    if(nSamples < nBaseline || nSamples < 2 * fitWidth + 1) continue;

    double baseline = std::accumulate(trace.begin(),
				      trace.begin() + nBaseline,
				      0.0) / nBaseline;

    auto maxItr = std::max_element(trace.begin(),
				   trace.end());
    
    int peakIndex = std::distance(trace.begin(),maxItr);

    if (peakIndex - fitWidth < 0 ||
	peakIndex + fitWidth >= nSamples) continue;

    HF1(seg + 40, trace[peakIndex] - baseline);
    //////////////////////////////////////
    //// gaussian template search    /////
    //////////////////////////////////////
    double bestScore = -1.0;
    double bestAmplitude = 0.0;
    double bestSigma = 0.0;

    int bestTime = peakIndex;

    int bestSigmaIndex = -1;
    int bestDt = 0;

    double scores[nSigma][2 * searchWidth + 1] = {};

    for(int s=0; s < nSigma; ++s){
      for(int dt = -searchWidth; dt <= searchWidth; ++dt){
	double yg = 0.0;

	for(int i = -fitWidth; i <= fitWidth; ++i){
	  double y = trace[peakIndex + i] - baseline;

	  double g = gaussianTemplate[s][templateCenter + i -dt];

	  yg += y * g;
	  
	}

	double norm = invG[s][dt + searchWidth];

	double amplitude = yg * norm;

	if(amplitude <= 0.0) continue;
	
	double score = yg*yg*norm;
	scores[s][dt + searchWidth] = score;

	if(score > bestScore){
	  bestScore = score;
	  bestAmplitude = amplitude;
	  bestTime = peakIndex + dt;
	  bestSigma = sigmaMin + s*sigmaStep;
	  bestSigmaIndex = s;
	  bestDt = dt;

	}
      }
    }
    if(bestScore < 0.0) continue;

    //////////////////////////////////////
    //// parabolic interpolation     /////
    //////////////////////////////////////

    double fittedSigma = bestSigma;
    std::cout<<"bestSigma = "<<bestSigma<<std::endl;
    double fittedTime = bestTime;
    HF1(seg+20, bestAmplitude);
    int s = bestSigmaIndex;
    int t = bestDt + searchWidth;

    ///sigma interpolation///
    if (s > 0 && s < nSigma - 1){
      fittedSigma += ParabolicInterpolation(
					    scores[s-1][t],
					    scores[s][t],
					    scores[s+1][t],
					    sigmaStep
					    );
    }
    ///Time interpolation///
    if (t > 0 && t < 2*searchWidth){
      fittedTime += ParabolicInterpolation(
					   scores[s][t-1],
					   scores[s][t],
					   scores[s][t+1],
					   1.0
					   );
    }

    //////////////////////////////////////
    //// Recalculate fitted amplitude/////    
    //////////////////////////////////////
    double yg = 0.0;
    double gg = 0.0;
    double yy = 0.0;

    double invSigma2 = 1.0 / (fittedSigma * fittedSigma);

    double fittedDt = fittedTime - peakIndex;

    for(int i = -fitWidth; i <= fitWidth; ++i){

      double y = trace[peakIndex + i] - baseline;

      double x = i - fittedDt;

      double g = std::exp(-0.5 *x*x*invSigma2);

      yg += y*g;
      gg += g*g;
      yy += y*y;
    }

    if(gg <= 0.0 || yy <= 0.0) continue;

    double fittedAmplitude = yg /gg;

    if(fittedAmplitude <= 0.0) continue;

    //////////////////////////////////////
    //// Checking fitting quality    /////    
    //////////////////////////////////////

    double fittedScore = yg * yg / gg;

    double rss = std::max(0.0, yy - fittedScore);

    double rmse = std::sqrt(rss / (2* fitWidth + 1));

    double nrmse = rmse / fittedAmplitude;

    double improvement = (fittedScore - bestScore) / yy;
    
    HF1(seg,fittedAmplitude);
    HF1(seg + 100,fittedTime);
    HF1(seg + 200,fittedSigma);

    HF1(seg + 300,nrmse);
    HF1(seg + 400,improvement);

    HF2(seg + 500, nrmse, fittedAmplitude);
    HF2(seg + 600, improvement, fittedAmplitude);    

    if(nrmse < 0.02){
      HF1(seg + 700,fittedAmplitude);
    }

    if(nrmse > 0.1){
      HF1(seg + 800,fittedAmplitude);
    }
  }
  


  /////////////////////////


  // rawData = new RawData;
  // rawData->DecodeHits();

  // for(Int_t i=0; i<100; ++i){
  //   HF1(i, (double)i);
  // }
  
  return true;
}

//_____________________________________________________________________________
Bool_t
ProcessingEnd()
{
  tree->Fill();
  return true;
}

//_____________________________________________________________________________
Bool_t
ConfMan::InitializeHistograms()
{
  for(Int_t i=0; i<12; ++i){
    HB1(i, Form("hist amplitude %d", i), 16384, 0., 16384.);
    HB1(i + 20, Form("hist amplitude %d w/o parabo", i), 16384, 0., 16384.);
    HB1(i + 40, Form("hist amplitude %d max point", i), 16384, 0., 16384.);
    HB1(i+100, Form("hist time(sampling) %d", i), 2048, 0., 2048.);
    HB1(i+200, Form("hist sigma(sampling) %d", i), 400, 90., 110.);
    HB1(i+300, Form("hist nrmse %d", i), 1000, 0., 1.);
    HB1(i+400, Form("hist improvement %d", i), 1000, -0.0001, 0.001);
    HB2(i+500, Form("hist nrmse vs amp %d", i), 1000, 0.0, 1.0,800,0.0,8000.0);
    HB2(i+600, Form("hist imp vs amp %d", i), 1000, -0.0001, 0.0001,800,0.0,8000.0);
    HB1(i+700, Form("hist amplitude w/ nrmse cut %d", i), 16384, 0., 16384.);
    HB1(i+800, Form("hist amplitude w/ but nrmse cut %d", i), 16384, 0., 16384.);
  }

  HBTree("tree","tree of mira");
  tree->Branch("runnum", &event.runnum, "runnum/I");
  tree->Branch("evnum",  &event.evnum,  "evnum/I");
  // tree->Branch("spill",  &event.spill,  "spill/I");

  HPrint();
  return true;
}

//_____________________________________________________________________________
Bool_t
ConfMan::InitializeParameterFiles()
{
  return
    InitializeParameter<UserParamMan>("USER");
}

//_____________________________________________________________________________
Bool_t
ConfMan::FinalizeProcess()
{
  return true;
}
