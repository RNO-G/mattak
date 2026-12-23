#ifndef __MATTAK_WAVEFORMS_H__
#define __MATTAK_WAVEFORMS_H__

#include <stdint.h>
#include <vector>
#include <array>
#include "TObject.h"
class TVirtualPad;
class TGraph;

#ifdef LIBRNO_G_SUPPORT
#include "rno-g.h"
#else
typedef int rno_g_waveform_t;
#endif


#include "mattak/Constants.h"
#include "mattak/Header.h"
#include "mattak/VoltageCalibration.h"

namespace mattak
{

  enum OffsetCorrectionStrategy 
  {
      MEDIAN,
      APPROX,
      FIT,
      AUTO 
  };

  // block offset correction functions

  // Compute the block offsets from the median value across the block in time-domain
  // @param trace: input trace to be corrected
  // @param offsets: output block offsets
  // @param block_size: number of samples in each block
  void computeBlockOffsetsMedian(const std::vector<double>& trace, std::vector<double>& offsets, int block_size);
  
  // Compute the block offsets from the average value across the block of the low-passed time-domain trace
  // @param trace: input trace to be corrected
  // @param offsets: output block offsets
  // @param block_size: number of samples in each block
  // @param sampling_rate: sampling rate
  // @param max_frequency: maximum frequency (in same units as sampling_rate) to consider when calculating the block offsets (usually this should be the lower edge of the signal band)
  void computeBlockOffsetsApproximate(const std::vector<double>& trace, std::vector<double>& offsets, int block_size, double sampling_rate, double max_frequency);
  
  // Compute the block offsets by minimizing the error with the block offset model with the low-passed trace in the frequency-domain (see https://rno-g.uchicago.edu/DocDB/cgi-bin/ShowDocument?docid=613)
  // @param trace: input trace to be corrected
  // @param offsets: output block offsets
  // @param block_size: number of samples in each block
  // @param sampling_rate: sampling rate
  // @param max_frequency: maximum frequency (in same units as sampling_rate) to consider when calculating the block offsets (usually this should be the lower edge of the signal band)
  void computeBlockOffsetsFit(const std::vector<double>& trace, std::vector<double>& offsets, int block_size, double sampling_rate, double max_frequency);
  
  // Compute the block offsets with an automatically chosen method based on the size of the approximate offsets 
  // @param trace: input trace to be corrected
  // @param offsets: output block offsets
  // @param block_size: number of samples in each block
  // @param sampling_rate: sampling rate
  // @param max_frequency: maximum frequency (in same units as sampling_rate) to consider when calculating the block offsets (usually this should be the lower edge of the signal band)
  void computeBlockOffsetsAuto(const std::vector<double>& trace, std::vector<double>& offsets, int block_size, double sampling_rate, double max_frequency);
  
  // Correct the block offsets 
  // @param trace: input trace to be corrected
  // @param corrected_trace: output trace with block offsets removed
  // @param offsets: input block offsets
  // @param block_size: number of samples in each block
  void correctBlockOffsets(const std::vector<double>& trace, std::vector<double>& corrected_trace, const std::vector<double>& offsets, int block_size);
  
  // Compute and correct the block offsets 
  // @param trace: input trace to be corrected
  // @param corrected_trace: output trace with block offsets removed
  // @param offsets: output block offsets
  // @param block_size: number of samples in each block
  // @param sampling_rate: sampling rate
  // @param max_frequency: maximum frequency (in same units as sampling_rate) to consider when calculating the block offsets (usually this should be the lower edge of the signal band)
  // @param method: method for calculating the block offsets (default is fit)
  void applyBlockOffsetCorrection(const std::vector<double>& trace, std::vector<double>& corrected_trace, std::vector<double>& offsets, int block_size, 
                                  double sampling_rate, double max_frequency, const OffsetCorrectionStrategy method = OffsetCorrectionStrategy::FIT);
  
  // Compute and correct the block offsets (overloaded for vector<int> inputs/outputs, wrapper converts to vector<double> and back) 
  // @param trace: input trace to be corrected
  // @param corrected_trace: output trace with block offsets removed
  // @param offsets: output block offsets
  // @param block_size: number of samples in each block
  // @param sampling_rate: sampling rate
  // @param max_frequency: maximum frequency (in same units as sampling_rate) to consider when calculating the block offsets (usually this should be the lower edge of the signal band)
  // @param method: method for calculating the block offsets (default is fit)
  void applyBlockOffsetCorrection(const std::vector<int>& trace, std::vector<int>& corrected_trace, std::vector<int>& offsets, int block_size, 
                                  double sampling_rate, double max_frequency, const OffsetCorrectionStrategy method = OffsetCorrectionStrategy::FIT);

  struct WaveformPlotOptions
  {

    bool autoscale = true;
    bool global_scale = true; //only relevant if autoscaling
    double scale_fact = 1.1;
    bool symmetric_scale = true;

    int rows = 0; // 0 = auto

    //only used when not autoscaling
    float min = -200;
    float max = 200;
    bool stats = true;
    uint32_t mask = 0xffffff;

    //used if not using an existing pad
    int width=1800;
    int height = 900;

    // only applicable with existing pad
    bool same = false;

    //time base
    bool ns = true;
    int min_sample = 0;
    int max_sample = -1;

    // style
    int line_color = kAzure +2;
    int line_width = 1;
    int line_style = 1;

     // map from CHANNEL NUMBER (not plotted waveform) to override line color
    std::map<int,int> line_colors_map;

    bool show_title = true;
    bool share_yaxis = false;//if true, rows will share y axis
    bool share_xaxis = false;//if true, columns will share x axis (implies show_title = false)

    int font = 0;
    double title_size = 0.1;

    double xlabel_size = 0.045;
    double xtitle_size = 0.065;
    double xtitle_offset = 0.75;
    double xlabel_offset = 0.005;
    bool xtitle_center = false;
    int xndivisions = 505;

    double ylabel_size = 0.045;
    double ytitle_size = 0.065;
    double ytitle_offset = 1.15;
    double ylabel_offset = 0.0035;
    bool ytitle_center = false;
    int yndivisions = 510;

    double left_margin = 0.15; // not used if share_yaxis and col > 0
    double bottom_margin = 0.1; // not used if share_xaxis and row not last

   //map from CHANNEL NUMBER (not plotted waveform) to annotation
    std::map<int,const char *> annotations_map;
    //map from CHANNEL NUMBER (not plotted waveform) to title
    std::map<int,const char *> titles_map;
  };


  class IWaveforms : public TObject
  {
    public:
    uint32_t run_number = 0;
    uint32_t event_number = 0;
    uint16_t station_number = 0;
    uint16_t buffer_length = 0;

    // This has to stay 3200 MHz forever. This value will be used for all data taken with the
    // board manager version < 2.18(or 19), when we did not read out the sampling rate from the
    // radiant directly.
    uint32_t radiant_sampling_rate = 3200;  // MHz
    float digitizer_readout_delay_ns[mattak::k::num_radiant_channels] = {0};

    virtual TGraph * makeGraph(int chan, bool ns = true) const = 0;
    virtual TVirtualPad* drawWaveforms(const WaveformPlotOptions & opt = WaveformPlotOptions(), TVirtualPad * where = nullptr) const = 0;
    ClassDef(IWaveforms, 2);
  };

  /**
   * This stores "raw" (unrolled, pedestal subtracted) data. The voltage calibration
   * has not been applied yet. The waveforms are stored uncalibrated because they take up
   * less space this way, but can be calibrated on the fly eventually.
   */
  class Waveforms : public IWaveforms
  {

    public:
      Waveforms() { ; }
      Waveforms(const rno_g_waveform_t * wf);

      //These are pedestal subtracted, so signed
      int16_t radiant_data[mattak::k::num_radiant_channels][mattak::k::num_radiant_samples] = {};

                                            

      virtual TGraph * makeGraph(int chan, bool ns = true) const;
      virtual TVirtualPad* drawWaveforms(const WaveformPlotOptions & opt = WaveformPlotOptions(), TVirtualPad * where = nullptr) const;

    ClassDef(Waveforms, 3);
  };


  /** This stores calibrated data with the voltage calibration applied.
   * Note that we could inherit from Waveforms but I'm not sure that makes sense
   * since then we'd also have the raw data (which we don't need here?) We
   * could define an interface that we both inherit from, but that might
   * require custom streamers for backwards compatibility, I'm not sure. It
   * might be worth doing that anyway, but I won't do that yet.  So instead,
   * we'll duplicate some things, annoyingly.
  **/

  class CalibratedWaveforms : public IWaveforms {

    public:

      CalibratedWaveforms() { ; }
      CalibratedWaveforms(const Waveforms & wf, const Header & h, const VoltageCalibration & vc, bool isOldFirmware = false);

      virtual TGraph * makeGraph(int chan, bool ns = true) const;
      virtual TVirtualPad* drawWaveforms(const WaveformPlotOptions & opt = WaveformPlotOptions(), TVirtualPad * where = nullptr) const;
      double radiant_data[mattak::k::num_radiant_channels][mattak::k::num_radiant_samples] = {};
      ClassDef(CalibratedWaveforms, 1);
  };

}

#endif
