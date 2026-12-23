#include "mattak/Waveforms.h"
#include "mattak/fft_utils.h"
#include "TStyle.h"
#include "TPad.h"
#include "TCanvas.h"
#include "TGraph.h"
#include "TLatex.h"
#include "TPaveText.h"
#include "TMatrixD.h"
#include "TVectorD.h"
#include "TDecompSVD.h"
#include "TDecompChol.h"
#include "TMath.h"
#include "TError.h"
#include <iostream>
#include <algorithm>
#include <stdexcept>
#include <vector>
#include <cmath>
#include <numeric>  

ClassImp(mattak::Waveforms);
ClassImp(mattak::IWaveforms);
ClassImp(mattak::CalibratedWaveforms);


mattak::Waveforms::Waveforms(const rno_g_waveform_t * wf )
  : Waveforms()
{

#ifndef LIBRNO_G_SUPPORT
  ::Error("mattak::Waveforms::Waveforms", "Not compiled with librno-g support");
  (void) wf;
#else
  this->run_number = wf->run_number;
  this->event_number = wf->event_number;
  this->buffer_length = wf->radiant_nsamples;
  this->station_number = wf->station;
  this->radiant_sampling_rate = wf->radiant_sampling_rate;

  for (unsigned i = 0; i < mattak::k::num_radiant_channels; i++)
  {
    if(wf->digitizer_readout_delay[i]!=0) this->digitizer_readout_delay_ns[i]=float(wf->digitizer_readout_delay[i])*128./float(wf->radiant_sampling_rate)*1000;
    memcpy(this->radiant_data[i], wf->radiant_waveforms[i], sizeof(int16_t) * mattak::k::num_radiant_samples);
  }

#endif
}

static double medianValue(const std::vector<double>& v)
{
  std::vector<double> copy = v;
  std::sort(copy.begin(), copy.end());

  if (copy.empty()) return 0.0;
  if (copy.size() % 2 == 0)
    return 0.5 * (copy[copy.size() / 2 - 1] + copy[copy.size() / 2]);
  return copy[copy.size() / 2];
}

std::vector<double> mattak::Waveforms::computeBlockOffsetsMedian(int chan, int block_size) const
{
  if (block_size <= 0)
    throw std::invalid_argument("block_size must be positive");

  if (chan < 0 || chan >= mattak::k::num_radiant_channels)
    throw std::invalid_argument("channel index out of range");

  const int n = mattak::k::num_radiant_samples;
  const int n_blocks = n / block_size;

  std::vector<double> offsets(n_blocks, 0.0);

  for (int b = 0; b < n_blocks; ++b) {
    std::vector<double> chunk;
    chunk.reserve(block_size);

    for (int i = 0; i < block_size; ++i) {
      const int idx = b * block_size + i;
      chunk.push_back(static_cast<double>(radiant_data[chan][idx]));
    }

    offsets[b] = medianValue(chunk);
  }

  return offsets;
}

std::vector<double> mattak::Waveforms::correctBlockOffsetsMedian(int chan, int block_size) const
{
  const auto offsets = computeBlockOffsetsMedian(chan, block_size);

  const int n = mattak::k::num_radiant_samples;
  const int n_blocks = n / block_size;

  std::vector<double> corrected(n, 0.0);

  for (int b = 0; b < n_blocks; ++b) {
    for (int i = 0; i < block_size; ++i) {
      const int idx = b * block_size + i;
      corrected[idx] = static_cast<double>(radiant_data[chan][idx]) - offsets[b];
    }
  }

  return corrected;
}

std::vector<double> mattak::Waveforms::computeBlockOffsetsApproximate(
    int chan, int block_size, double sampling_rate, double max_frequency) const
{
  if (block_size <= 0)
    throw std::invalid_argument("block_size must be positive");

  if (chan < 0 || chan >= mattak::k::num_radiant_channels)
    throw std::invalid_argument("channel index out of range");

  const int n = mattak::k::num_radiant_samples;
  const int n_blocks = n / block_size;
  const double dt = 1.0 / sampling_rate;

  // Build trace
  std::vector<double> trace(n);
  for (int i = 0; i < n; ++i)
    trace[i] = static_cast<double>(radiant_data[chan][i]);

  // Compute FFT
  auto spectrum = rfft(trace);

  // Zero out frequencies outside [0, max_frequency]
  int n_freq = spectrum.size();
  for (int k = 0; k < n_freq; ++k) {
    double f = static_cast<double>(k) / (n * dt);
    if (!(f > 0.0 && f < max_frequency))
      spectrum[k] = {0.0, 0.0};
  }

  // Inverse FFT to get filtered trace
  auto filtered_trace = irfft(spectrum, n);

  // Compute global mean of raw trace
  double global_mean = std::accumulate(trace.begin(), trace.end(), 0.0) / n;

  // Compute per-block offsets from filtered trace
  std::vector<double> offsets(n_blocks);
  for (int b = 0; b < n_blocks; ++b) {
    double sum = 0.0;
    for (int i = 0; i < block_size; ++i)
      sum += filtered_trace[b * block_size + i];
    offsets[b] = sum / block_size + global_mean;
  }

  return offsets;
}

std::vector<double> mattak::Waveforms::correctBlockOffsetsApproximate(
    int chan, int block_size, double sampling_rate, double max_frequency) const
{
  const auto offsets = computeBlockOffsetsApproximate(chan, block_size, sampling_rate, max_frequency);

  const int n = mattak::k::num_radiant_samples;
  const int n_blocks = n / block_size;

  std::vector<double> corrected(n, 0.0);

  for (int b = 0; b < n_blocks; ++b) {
    for (int i = 0; i < block_size; ++i) {
      const int idx = b * block_size + i;
      corrected[idx] = static_cast<double>(radiant_data[chan][idx]) - offsets[b];
    }
  }

  return corrected;
}

std::vector<double> mattak::Waveforms::computeBlockOffsetsFit(
    int chan, int block_size, double sampling_rate, double max_frequency) const
{
  if (block_size <= 0)
    throw std::invalid_argument("block_size must be positive");

  if (chan < 0 || chan >= mattak::k::num_radiant_channels)
    throw std::invalid_argument("channel index out of range");

  const int n = mattak::k::num_radiant_samples;
  const int n_blocks = n / block_size;
  const double dt = 1.0 / sampling_rate;
  const double dFreq = 1. / (n * dt);

  const double block_width = block_size * dt; 

  // Build trace
  std::vector<double> trace(n);
  for (int i = 0; i < n; ++i)
    trace[i] = static_cast<double>(radiant_data[chan][i]);

  // Compute FFT
  auto spectrum = rfft(trace);
  
  // Compute number of frequency bins in [0, max_frequency)
  int n_freq = spectrum.size();
  int n_freq_lowpass = 0;
  for (int k = 0; k < n_freq; ++k) {
    const double f = k * dFreq; 
    if (!(f < max_frequency))
      break;
    n_freq_lowpass++;
  }

  // Collect "data" to be fit in range [0, max_frequency)
  std::vector<double> angFreq(n_freq_lowpass);
  std::vector<double> specMag(n_freq_lowpass);
  std::vector<double> specPhase(n_freq_lowpass);
  for (int k = 0; k < n_freq_lowpass; ++k) {
    const double f = k * dFreq;
    angFreq[k] = 2. * M_PI * f;
    
    specMag[k] = std::abs(spectrum[k]);
    specPhase[k] = std::arg(spectrum[k]);
  }

  // Calculate the constants of the "model" whose parameters are solved for
  // Note that since the blocks are all equal width, the model parameters' magnitudes are block-independent
  std::vector<double> constMag(n_freq_lowpass);  
  std::vector< std::vector<double> > constPhase(n_blocks, std::vector<double>(n_freq_lowpass));  
  for (int k = 0; k < n_freq_lowpass; ++k) {
    const double thisAngFreq = angFreq[k];

    if (thisAngFreq == 0) 
      constMag[k] = block_width / dt;
    else
      constMag[k] = TMath::Sin(block_width * thisAngFreq / 2.) / TMath::Sin(dt * thisAngFreq / 2.);

    for (int b = 0; b < n_blocks; ++b) {
      const double block_start = b * block_width; // start time of the block 

      constPhase[b][k] = -thisAngFreq*((block_width - dt) / 2. + block_start);
    }
  }

  // Calculate the block offsets
  // we do this by minimizing the squared error between the low passed spectrum and the block offsets model
  // since the model is linear in its parameters, this can be done exactly by solving a matrix equation, so we start by setting that up
  // note that the squared error has been simplified here so it can be written directly in terms of real numbers
  
  // first we construct the matrix and vector
  TMatrixDSym M(n_blocks);
  TVectorD b(n_blocks);
  for (int b1 = 0; b1 < n_blocks; ++b1) {
    
    std::vector<double>& constMag1 = constMag; // magnitude is block-independent
    std::vector<double>& constPhase1 = constPhase[b1];
   
    // construct matrix element 
    for (int b2 = 0; b2 <= b1; ++b2) {

      std::vector<double>& constMag2 = constMag; // magnitude is block-independent
      std::vector<double>& constPhase2 = constPhase[b2];

      double valM = 0.;
      for (int k = 0; k < n_freq_lowpass; ++k)
        valM += constMag1[k] * constMag2[k] * TMath::Cos(constPhase1[k] - constPhase2[k]);
    
      M(b1, b2) = valM;
      M(b2, b1) = valM; // symmetrize
    }

    // construct vector element
    double valb = 0.;
    for (int k = 0; k < n_freq_lowpass; ++k) 
      valb += specMag[k] * constMag1[k] * TMath::Cos(specPhase[k] - constPhase1[k]);
    b(b1) = valb;    
  }

  // now we solve the equation M*A = b, where A is a vector of block offset amplitudes
  TDecompChol chol(M); // fast, but requires M be positive-definite (which should be the case here)
  Bool_t ok;
  TVectorD A = chol.Solve(b, ok);
  if(!ok) {
    // if this ever happens, its possible the matrix M is somehow not positive definite,
    // in which case we fallback to TDecompSVD (will be a bit slower but workable)
    std::cerr << "Block offsets were not solvable via Cholesky decomposition, matrix may not be positive definite." << std::endl;
    std::cerr << "If this happens often, there may be a bug or something weird about the data." << std::endl;
    std::cerr << "Falling back to SVD..." << std::endl;
    TDecompSVD svd(M);
    A = svd.Solve(b, ok);

    if(!ok) // if this breaks, there's probably some bug or something weird about the data
      throw std::runtime_error("Block offsets could not be solved for!"); 
  }

  // convert TVectorD back to a standard vector
  std::vector<double> offsets(A.GetMatrixArray(), A.GetMatrixArray() + A.GetNrows());
  
  return offsets; 
}

std::vector<double> mattak::Waveforms::correctBlockOffsetsFit(
    int chan, int block_size, double sampling_rate, double max_frequency) const
{
  const auto offsets = computeBlockOffsetsFit(chan, block_size, sampling_rate, max_frequency);

  const int n = mattak::k::num_radiant_samples;
  const int n_blocks = n / block_size;

  std::vector<double> corrected(n, 0.0);

  // remove block offsets
  for (int b = 0; b < n_blocks; ++b) {
    for (int i = 0; i < block_size; ++i) {
      const int idx = b * block_size + i;
      corrected[idx] = static_cast<double>(radiant_data[chan][idx]) - offsets[b];
    }
  }

  // zero mean
  const double global_mean = std::accumulate(corrected.begin(),
                                             corrected.end(), 0.0) / (double)n;
  for (int i = 0; i < n; ++i)
    corrected[i] -= global_mean;

  return corrected;
}

std::vector<double> mattak::Waveforms::computeBlockOffsetsAuto(
    int chan, int block_size, double sampling_rate, double max_frequency) const
{
    if (block_size <= 0)
        throw std::invalid_argument("block_size must be positive");

    if (chan < 0 || chan >= mattak::k::num_radiant_channels)
        throw std::invalid_argument("channel index out of range");

    const int n = mattak::k::num_radiant_samples;
    const int n_blocks = n / block_size;

    // First compute approximate offsets
    auto approx_offsets = computeBlockOffsetsApproximate(chan, block_size, sampling_rate, max_frequency);

    // Get the original trace for Vrms calculation
    std::vector<double> trace(n);
    for (int i = 0; i < n; ++i)
        trace[i] = static_cast<double>(radiant_data[chan][i]);

    // Calculate Vrms
    double sum = 0.0, sum_sq = 0.0;
    for (double v : trace) {
        sum += v;
        sum_sq += v * v;
    }
    double mean = sum / n;
    double variance = (sum_sq / n) - (mean * mean);
    double vrms = sqrt(variance);

    // Find maximum absolute offset
    double max_offset = 0.0;
    for (double offset : approx_offsets) {
        double abs_offset = std::abs(offset);
        if (abs_offset > max_offset) {
            max_offset = abs_offset;
        }
    }

    // Decide whether to use approximate or fit based on threshold
    bool perform_fit = max_offset > 0.5 * vrms;

    if (perform_fit) {
        std::cerr << "Trace has large block offsets (>"
                  << static_cast<int>(100 * max_offset / vrms)
                  << "% of Vrms), removing by fitting." << std::endl;
        return computeBlockOffsetsFit(chan, block_size, sampling_rate, max_frequency);
    } else {
        return approx_offsets;
    }
}

std::vector<double> mattak::Waveforms::correctBlockOffsetsAuto(
    int chan, int block_size, double sampling_rate, double max_frequency) const
{
    const auto offsets = computeBlockOffsetsAuto(chan, block_size, sampling_rate, max_frequency);

    const int n = mattak::k::num_radiant_samples;
    const int n_blocks = n / block_size;

    std::vector<double> corrected(n, 0.0);

    for (int b = 0; b < n_blocks; ++b) {
        for (int i = 0; i < block_size; ++i) {
            const int idx = b * block_size + i;
            corrected[idx] = static_cast<double>(radiant_data[chan][idx]) - offsets[b];
        }
    }

    return corrected;
}

mattak::CalibratedWaveforms::CalibratedWaveforms(const Waveforms & wf, const Header & hdr,  const VoltageCalibration & vc, bool isOldFirmware)
{
  run_number = wf.run_number;
  event_number = wf.event_number;
  station_number = wf.station_number;
  buffer_length = wf.buffer_length;

  if (hdr.run_number != wf.run_number && hdr.event_number != wf.run_number && hdr.station_number != wf.station_number)
  {
    ::Warning("mattak::CalibratedWaveforms::CalibratedWaveforms", "Possible event-header mismatch (waveform run %d event %d, header run %d event %d)",
              (int) wf.run_number, (int) wf.event_number, (int) hdr.run_number, (int) hdr.event_number);
  }

  for (int ch = 0; ch < mattak::k::num_radiant_channels; ch++)
  {
    vc.apply(ch, buffer_length, wf.radiant_data[ch], hdr.trigger_info.radiant_info.start_windows[ch][0], radiant_data[ch], isOldFirmware);
  }
}

template <typename T>
static const char * getYaxisLabel () { return "amplitude [arb]" ; }

template<>
const char * getYaxisLabel<mattak::Waveforms> () { return "amplitude [adu]"; }

template<>
const char * getYaxisLabel<mattak::CalibratedWaveforms> () { return "amplitude [V]"; }


template <typename T>
TGraph* graphImpl(const T & wf, int chan, bool ns)
{
  TGraph * g  = new TGraph(wf.buffer_length);
  g->SetBit(TGraph::kNotEditable);
  g->SetBit(TGraph::kIsSortedX);

  double rate = wf.radiant_sampling_rate / 1000.;
  for (int isamp = 0; isamp < wf.buffer_length; isamp++)
  {
    double x = ns ? isamp/rate : isamp;
    g->GetX()[isamp] = x;
    g->GetY()[isamp] = wf.radiant_data[chan][isamp];
  }


  g->GetXaxis()->SetTitle(ns ? "time [ns]" : "sample number");
  g->GetXaxis()->SetLimits(g->GetX()[0], g->GetX()[wf.buffer_length-1]);
  g->GetXaxis()->SetRangeUser(g->GetX()[0], g->GetX()[wf.buffer_length-1]);
  g->GetYaxis()->SetTitle(getYaxisLabel<T>());

  g->SetName(Form("g_s%d_r%d_e%d_ch%d", wf.station_number, wf.run_number, wf.event_number, chan));
  g->SetTitle(Form("Station %d, Run %d, Event %d, Ch %d", wf.station_number, wf.run_number, wf.event_number, chan));

  return g;
}

template <typename T>
static TVirtualPad * drawImpl(const T & wf, const mattak::WaveformPlotOptions & opt, TVirtualPad * where)
{
  int nplots = __builtin_popcount(opt.mask);
  if (!nplots) return nullptr;

  bool use_same = opt.same && where; 
  if (!where )
  {
    where = new TCanvas(Form("c_s%d_r%d_ev%d", wf.station_number, wf.run_number, wf.event_number), Form("Station %d, Run %d, Event %d", wf.station_number, wf.run_number, wf.event_number), opt.width, opt.height);
  }


  //figure out how to divide the canvases

  int nrows = 1;
  int ncols = 1;

  double left_margin =opt.left_margin < 0.02 ? 0.02 : opt.left_margin;
  double first_col_ratio = 1;

  if (nplots > 1 && !use_same)
  {

    where->Clear();
    nrows =opt.rows ?:
                nplots < 4 ? 1:
                nplots < 9 ? 2:
                nplots < 12? 3:
                4;

    ncols = ceil (nplots / (float(nrows)));

    if (!opt.share_xaxis && !opt.share_yaxis)
    {
      where->Divide(ncols,nrows,0.0001,0.0001);
    }
    else
    {
      where->cd();
      double eps = 0.0001;
      first_col_ratio = 1. /( 1- (left_margin - 0.02));
      double first_row_ratio = 1. /( 1- (0.09));

      double total_x = first_col_ratio + ncols-1;
      double total_y = first_row_ratio + nrows-1;
      double first_col_width = first_col_ratio / total_x;
      double first_row_width = first_row_ratio / total_y;
      double row_width = 1. / total_y;
      double col_width = 1. / total_x;

      for (int irow = 0; irow < nrows; irow++)
      {
        double y = (irow > 0 ) * (first_row_width + (irow-1) * row_width);
        double ynext =  first_row_width + (irow) * row_width;
        for (int icol = 0; icol < ncols; icol++)
        {
          double x = (icol > 0 ) * (first_col_width + (icol-1) * col_width);
          double xnext =  first_col_width + (icol) * col_width;

          TPad * p = new TPad(Form("%s_%d_%d", where->GetName(),irow,icol), Form("%d%d", irow,icol), x+eps,y+eps, xnext-eps,ynext-eps);
          p->SetNumber(1+icol+ ncols * irow);
          p->Draw();
        }
      }
      where->Modified();
    }
  }




  double gmin = DBL_MAX;
  double gmax = -DBL_MAX;

  int ipad = nplots == 1 ? 0 : 1;
  if (opt.global_scale)
  {
    for (int ichan = 0; ichan < mattak::k::num_radiant_channels; ichan++)
    {
      if ( (1 <<ichan) & ~opt.mask) continue;
      for (int isamp = 0; isamp < wf.buffer_length; isamp++)
      {
        if (wf.radiant_data[ichan][isamp] > gmax)
          gmax = wf.radiant_data[ichan][isamp];

        if (wf.radiant_data[ichan][isamp] < gmin)
          gmin = wf.radiant_data[ichan][isamp];
      }
    }
  }


  int chan_counter = 0;
  for (int ichan = 0; ichan < mattak::k::num_radiant_channels; ichan++)
  {

    if ((1<<ichan) & ~opt.mask) continue;

    where->cd(ipad++);

//    TGraph * g  = new TGraph(wf.buffer_length);
    TGraph * g =graphImpl(wf, ichan, opt.ns);

    if (opt.titles_map.count(ichan)) g->SetTitle(opt.titles_map.at(ichan));

    if (!opt.show_title || opt.share_xaxis) g->SetTitle("");

    g->SetBit(TGraph::kCanDelete);

    double this_min = DBL_MAX;
    double this_max  = -DBL_MAX;
    if (!opt.global_scale || opt.stats)
    {
      for (int isamp = 0; isamp < wf.buffer_length; isamp++)
      {
         if (g->GetY()[isamp] > this_max) this_max = g->GetY()[isamp];
         if (g->GetY()[isamp] < this_min) this_min = g->GetY()[isamp];
      }
    }

    if (!opt.autoscale)
    {
      g->GetYaxis()->SetRangeUser(opt.min,opt.max);
    }
    else
    {
      if (!opt.global_scale)
      {
        gmin = this_min;
        gmax = this_max;
      }

      if (opt.symmetric_scale)
      {
        double abs_max = gmax > -gmin ? gmax : -gmin;
        abs_max *= opt.scale_fact;
        g->GetYaxis()->SetRangeUser(-abs_max, abs_max);
      }
      else
      {
        g->GetYaxis()->SetRangeUser(gmin*opt.scale_fact, gmax*opt.scale_fact);
      }
    }

    int min_sample = opt.min_sample;
    int max_sample = opt.max_sample;

    while (min_sample < 0) min_sample += g->GetN();
    while (max_sample < 0) max_sample += g->GetN();
    if (min_sample >= g->GetN()) min_sample = 0;
    if (max_sample >= g->GetN()) max_sample = g->GetN()-1;

    double min_t = g->GetX()[min_sample];
    double max_t = g->GetX()[max_sample];
    g->GetXaxis()->SetRangeUser(min_t,max_t);

    g->SetLineColor(opt.line_colors_map.count(ichan) ? opt.line_colors_map.at(ichan) : opt.line_color);
    g->SetLineWidth(opt.line_width);
    g->SetLineStyle(opt.line_style);

    int row = chan_counter / ncols;
    int col = chan_counter % ncols;
    double text_scale_factor = col == 0 ? 1. / first_col_ratio : 1 ;

    //pixel size fonts
    if (opt.font % 10 == 3)  text_scale_factor = 1;

    TString the_title = g->GetTitle();
    g->SetTitle(""); // we'll draw it ourselves...

    g->Draw(use_same ? "lsame" : "al");

    if (!use_same)
    {
      gPad->SetGridx();
      gPad->SetGridy();
    }


    TLatex ltx;
    ltx.SetTextFont(opt.font ?: 42);
    ltx.SetTextSize(opt.title_size * text_scale_factor);



    gPad->SetRightMargin(0.02);


    if (!opt.share_yaxis || col == 0)
    {
      gPad->SetLeftMargin(opt.left_margin);
      g->GetYaxis()->SetTitleSize(opt.ytitle_size * text_scale_factor);
      g->GetYaxis()->SetLabelSize(opt.ylabel_size * text_scale_factor);
      g->GetYaxis()->SetLabelOffset(opt.ylabel_offset / text_scale_factor);
      g->GetYaxis()->CenterTitle(opt.ytitle_center * text_scale_factor);
      g->GetYaxis()->SetTitleOffset(opt.ytitle_offset / text_scale_factor);
      if (opt.font)
      {
        g->GetYaxis()->SetTitleFont(opt.font);
        g->GetYaxis()->SetLabelFont(opt.font);
      }
    }
    else
    {
      gPad->SetLeftMargin(0.02);
      g->GetYaxis()->SetTitle("");
      g->GetYaxis()->SetLabelSize(0);
    }


    if (!opt.share_xaxis || row == nrows - 1)
    {
      g->GetXaxis()->SetTitleSize(opt.xtitle_size * text_scale_factor);
      g->GetXaxis()->SetTitleOffset(opt.xtitle_offset / text_scale_factor);
      g->GetXaxis()->SetLabelOffset(opt.xlabel_offset  + (1-text_scale_factor) * opt.xlabel_size);
      g->GetXaxis()->SetLabelSize(opt.xlabel_size * text_scale_factor);
      g->GetXaxis()->CenterTitle(opt.xtitle_center * text_scale_factor);

      if (opt.font)
      {
        g->GetXaxis()->SetTitleFont(opt.font);
        g->GetXaxis()->SetLabelFont(opt.font);
      }
      gPad->SetBottomMargin(opt.bottom_margin);
    }
    else
    {
      g->GetXaxis()->SetTitle("");
      g->GetXaxis()->SetLabelSize(0);
      gPad->SetBottomMargin(0.01);
    }

    g->GetYaxis()->SetNdivisions(opt.yndivisions);
    g->GetXaxis()->SetNdivisions(opt.xndivisions);

    if (!opt.show_title || opt.share_xaxis) gPad->SetTopMargin(0.01);
    else
    {
      ltx.SetTextAlign(22);
      ltx.DrawLatexNDC(0.5, 0.95, the_title.Data());
    }


    if (opt.annotations_map.count(ichan))
    {
      ltx.SetTextAlign(11);
      ltx.DrawLatexNDC(opt.share_yaxis && col > 0 ? 0.1 : 0.1 + opt.left_margin, 0.8, opt.annotations_map.at(ichan));
    }



    if (opt.stats)
    {
      TPaveText * pt = new TPaveText(0.75,0.7,0.99,0.9,"NB NDC");
      pt->SetFillStyle(0);
      pt->SetLineWidth(0);
      pt->SetBit(TObject::kCanDelete);
      pt->AddText(Form("#mu: %g",g->GetMean(2)));
      pt->AddText(Form("#sigma: %g",g->GetRMS(2)));
      pt->AddText(Form("V_{pp}: %g",this_max-this_min));
      pt->Draw();
    }
    chan_counter++;
  }
  return where;
}


TVirtualPad * mattak::Waveforms::drawWaveforms(const WaveformPlotOptions & opt, TVirtualPad * where)  const
{
  return drawImpl(*this, opt, where);
}

TVirtualPad * mattak::CalibratedWaveforms::drawWaveforms(const WaveformPlotOptions & opt, TVirtualPad * where)  const
{
  return drawImpl(*this, opt, where);
}


TGraph * mattak::Waveforms::makeGraph(int chan, bool ns)  const
{
  return graphImpl(*this, chan,ns);
}

TGraph * mattak::CalibratedWaveforms::makeGraph(int chan, bool ns)  const
{
  return graphImpl(*this, chan,ns);
}
