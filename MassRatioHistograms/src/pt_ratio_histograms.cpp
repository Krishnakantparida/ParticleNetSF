#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TPad.h"
#include "TString.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"
#include "TTreeFormula.h"
#include "TLorentzVector.h"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

struct Options {
  std::string nominalDir = "/eos/cms/store/group/phys_jetmet/lpaizano/Run3/2024/mc_nom";
  std::string systematicsDir = "/eos/cms/store/group/phys_jetmet/lpaizano/Run3/2024/mc_sys";
  std::string outputDir = "pt_ratio_output";
  std::string treeName = "Events";
  std::string score = "fj_1_tau21";
  std::string wpRegion = "both";
  std::string match = "inclusive";
  double lumi = 109.08;
  double wpMin = 0.00;
  double wpMax = 0.45;
  double ptMin = 200.0;
  double ptMax = 1200.0;
  int bins = 50;
  double ratioMin = 0.0;
  double ratioMax = 1.2;
  bool weighted = true;
};

struct Sample {
  std::string process;
  std::string fileName;
};

struct Variation {
  std::string name;
  std::string title;
  int color;
  int lineStyle;
};

void printUsage(const char *argv0) {
  std::cout
      << "Usage: " << argv0 << " [options]\n\n"
      << "Options:\n"
      << "  --nominal-dir DIR       Directory containing nominal MC ROOT files\n"
      << "  --systematics-dir DIR   Directory containing jes/jer variation directories\n"
      << "  --output-dir DIR        Output directory [pt_ratio_output]\n"
      << "  --tree NAME             TTree name [Events]\n"
      << "  --lumi VALUE            Integrated luminosity multiplier [109.08]\n"
      << "  --score EXPR            Tagger score expression [fj_1_tau21]\n"
      << "  --wp-min VALUE          Lower pass score bound [0.00]\n"
      << "  --wp-max VALUE          Upper pass score bound [0.45]\n"
      << "  --wp-region REGION      pass, fail, both, or none [both]\n"
      << "  --match REGION          inclusive, p3, p2, or p1 [inclusive]\n"
      << "  --pt-min VALUE          fj_1_pt lower bound [200]\n"
      << "  --pt-max VALUE          fj_1_pt upper bound [800]\n"
      << "  --bins VALUE            Histogram bins [60]\n"
      << "  --ratio-min VALUE       Histogram x minimum [0]\n"
      << "  --ratio-max VALUE       Histogram x maximum [1.2]\n"
      << "  --unweighted            Fill raw event counts instead of MC weights\n"
      << "  --help                  Print this message\n";
}

double parseDouble(const char *value, const std::string &name) {
  char *end = nullptr;
  const double parsed = std::strtod(value, &end);
  if (end == value || *end != '\0') {
    throw std::runtime_error("Invalid numeric value for " + name + ": " + value);
  }
  return parsed;
}

int parseInt(const char *value, const std::string &name) {
  char *end = nullptr;
  const long parsed = std::strtol(value, &end, 10);
  if (end == value || *end != '\0') {
    throw std::runtime_error("Invalid integer value for " + name + ": " + value);
  }
  return static_cast<int>(parsed);
}

Options parseOptions(int argc, char **argv) {
  Options opts;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    auto requireValue = [&](const std::string &name) -> const char * {
      if (i + 1 >= argc) {
        throw std::runtime_error("Missing value for " + name);
      }
      return argv[++i];
    };

    if (arg == "--help") {
      printUsage(argv[0]);
      std::exit(0);
    } else if (arg == "--nominal-dir") {
      opts.nominalDir = requireValue(arg);
    } else if (arg == "--systematics-dir") {
      opts.systematicsDir = requireValue(arg);
    } else if (arg == "--output-dir") {
      opts.outputDir = requireValue(arg);
    } else if (arg == "--tree") {
      opts.treeName = requireValue(arg);
    } else if (arg == "--lumi") {
      opts.lumi = parseDouble(requireValue(arg), arg);
    } else if (arg == "--score") {
      opts.score = requireValue(arg);
    } else if (arg == "--wp-min") {
      opts.wpMin = parseDouble(requireValue(arg), arg);
    } else if (arg == "--wp-max") {
      opts.wpMax = parseDouble(requireValue(arg), arg);
    } else if (arg == "--wp-region") {
      opts.wpRegion = requireValue(arg);
    } else if (arg == "--match") {
      opts.match = requireValue(arg);
    } else if (arg == "--pt-min") {
      opts.ptMin = parseDouble(requireValue(arg), arg);
    } else if (arg == "--pt-max") {
      opts.ptMax = parseDouble(requireValue(arg), arg);
    } else if (arg == "--bins") {
      opts.bins = parseInt(requireValue(arg), arg);
    } else if (arg == "--ratio-min") {
      opts.ratioMin = parseDouble(requireValue(arg), arg);
    } else if (arg == "--ratio-max") {
      opts.ratioMax = parseDouble(requireValue(arg), arg);
    } else if (arg == "--unweighted") {
      opts.weighted = false;
    } else {
      throw std::runtime_error("Unknown option: " + arg);
    }
  }

  if (opts.bins <= 0) {
    throw std::runtime_error("--bins must be positive");
  }
  if (opts.ratioMax <= opts.ratioMin) {
    throw std::runtime_error("--ratio-max must be larger than --ratio-min");
  }
  if (opts.ptMax <= opts.ptMin) {
    throw std::runtime_error("--pt-max must be larger than --pt-min");
  }
  return opts;
}

TString numeric(double value) {
  return TString::Format("%.12g", value);
}

TString baseSelection(const Options &opts) {
  return "(passmetfilters && passMuTrig"
         " && abs(fj_1_eta)<2.4"
         " && fj_1_pt>=" +
         numeric(opts.ptMin) + " && fj_1_pt<" + numeric(opts.ptMax) +
         " && leptonicW_pt>150."
         " && fj_1_pt>0."
	 " && fj_1_rawmass>10."
         " && fj_1_sdmass>10.)";
}

TString wpSelection(const Options &opts) {
  const TString pass = "(" + TString(opts.score.c_str()) + ">" + numeric(opts.wpMin) +
                       " && " + TString(opts.score.c_str()) + "<=" +
                       numeric(opts.wpMax) + ")";
  const TString fail = "(" + TString(opts.score.c_str()) + ">" + numeric(opts.wpMax) +
                       " && " + TString(opts.score.c_str()) + "<=0.75)";

  if (opts.wpRegion == "pass") {
    return pass;
  }
  if (opts.wpRegion == "fail") {
    return fail;
  }
  if (opts.wpRegion == "both") {
    return "((" + pass + ") || (" + fail + "))";
  }
  if (opts.wpRegion == "none") {
    return "(1)";
  }
  throw std::runtime_error("--wp-region must be pass, fail, both, or none");
}

TString matchSelection(const Options &opts) {
  const TString p3 =
      "((fj_1_dr_T_Wq_max<0.8) && (fj_1_dr_T_b<0.8))";
  const TString p2 =
      "((fj_1_T_Wq_max_pdgId==0 && fj_1_dr_W_daus<0.8) || "
      "(fj_1_T_Wq_max_pdgId!=0 && fj_1_dr_T_b>=0.8 && "
      "fj_1_dr_T_Wq_max<0.8))";
  const TString p1 = "(!(" + p3 + " || " + p2 + "))";

  if (opts.match == "inclusive") {
    return "(1)";
  }
  if (opts.match == "p3") {
    return p3;
  }
  if (opts.match == "p2") {
    return p2;
  }
  if (opts.match == "p1") {
    return p1;
  }
  throw std::runtime_error("--match must be inclusive, p3, p2, or p1");
}

TString fullSelection(const Options &opts) {
  return "(" + baseSelection(opts) + " && " + wpSelection(opts) + " && " +
         matchSelection(opts) + ")";
}

TString weightExpression(const Options &opts) {
  if (!opts.weighted) {
    return "1";
  }
  return numeric(opts.lumi) + "*(puweight_nom*xsecWeight*genWeight*topptWeight)";
}

std::unique_ptr<TFile> openFile(const std::string &path) {
  std::unique_ptr<TFile> file(TFile::Open(path.c_str(), "READONLY"));
  if (!file || file->IsZombie()) {
    throw std::runtime_error("Could not open ROOT file: " + path);
  }
  return file;
}

TTree *getTree(TFile *file, const std::string &treeName, const std::string &path) {
  auto *tree = dynamic_cast<TTree *>(file->Get(treeName.c_str()));
  if (!tree) {
    throw std::runtime_error("Could not find tree '" + treeName + "' in " + path);
  }
  return tree;
}

void addFileToHistogram(TH1D *hist, const Options &opts, const Sample &sample,
                        const std::string &path) {
  auto file = openFile(path);
  TTree *tree = getTree(file.get(), opts.treeName, path);
  const TString selection = fullSelection(opts);
  std::cout << "Projecting " << sample.process << ": " << path << "\n"
            << "  selection = " << selection << "\n";

  TTreeFormula selectFormula("selectFormula", selection, tree);
  TTreeFormula weightFormula("weightFormula", weightExpression(opts), tree);
  TTreeFormula fjPtFormula("fjPtFormula", "fj_1_pt", tree);
  TTreeFormula sj1PtFormula("sj1PtFormula", "fj_1_sj1_pt", tree);
  TTreeFormula sj1EtaFormula("sj1EtaFormula", "fj_1_sj1_eta", tree);
  TTreeFormula sj1PhiFormula("sj1PhiFormula", "fj_1_sj1_phi", tree);
  TTreeFormula sj1MassFormula("sj1MassFormula", "fj_1_sj1_rawmass", tree);
  TTreeFormula sj2PtFormula("sj2PtFormula", "fj_1_sj2_pt", tree);
  TTreeFormula sj2EtaFormula("sj2EtaFormula", "fj_1_sj2_eta", tree);
  TTreeFormula sj2PhiFormula("sj2PhiFormula", "fj_1_sj2_phi", tree);
  TTreeFormula sj2MassFormula("sj2MassFormula", "fj_1_sj2_rawmass", tree);

  TLorentzVector sj1;
  TLorentzVector sj2;
  const Long64_t nEntries = tree->GetEntries();
  for (Long64_t iEntry = 0; iEntry < nEntries; ++iEntry) {
    tree->LoadTree(iEntry);
    tree->GetEntry(iEntry);
    if (selectFormula.EvalInstance() <= 0.0) {
      continue;
    }

    const double fjPt = fjPtFormula.EvalInstance();
    const double sj1Pt = sj1PtFormula.EvalInstance();
    const double sj1Eta = sj1EtaFormula.EvalInstance();
    const double sj1Phi = sj1PhiFormula.EvalInstance();
    const double sj1Mass = sj1MassFormula.EvalInstance();
    const double sj2Pt = sj2PtFormula.EvalInstance();
    const double sj2Eta = sj2EtaFormula.EvalInstance();
    const double sj2Phi = sj2PhiFormula.EvalInstance();
    const double sj2Mass = sj2MassFormula.EvalInstance();

    if (!std::isfinite(fjPt) || !std::isfinite(sj1Pt) ||
        !std::isfinite(sj1Eta) || !std::isfinite(sj1Phi) ||
        !std::isfinite(sj1Mass) || !std::isfinite(sj2Pt) ||
        !std::isfinite(sj2Eta) || !std::isfinite(sj2Phi) ||
        !std::isfinite(sj2Mass) || fjPt <= 0.0 || sj1Pt <= 0.0 ||
        sj2Pt <= 0.0) {
      continue;
    }

    sj1.SetPtEtaPhiM(sj1Pt, sj1Eta, sj1Phi, sj1Mass);
    sj2.SetPtEtaPhiM(sj2Pt, sj2Eta, sj2Phi, sj2Mass);

    const double ratio = (sj1 + sj2).Pt() / fjPt;
    const double weight = weightFormula.EvalInstance();
    if (std::isfinite(ratio) && std::isfinite(weight) && ratio > 0.0) {
      hist->Fill(ratio, weight);
    }
  }
}

std::unique_ptr<TH1D> makeCombinedHistogram(
    const std::string &name, const std::string &title, const Options &opts,
    const std::vector<std::pair<Sample, std::string>> &inputs) {
  auto hist = std::make_unique<TH1D>(name.c_str(), title.c_str(), opts.bins,
                                    opts.ratioMin, opts.ratioMax);
  hist->Sumw2();
  hist->SetDirectory(nullptr);

  for (const auto &input : inputs) {
    addFileToHistogram(hist.get(), opts, input.first, input.second);
  }
  return hist;
}

std::vector<Sample> samples() {
  return {
      {"diboson", "diboson_tree.root"},
      {"singletop", "singletop_tree.root"},
      {"ttbar-powheg", "ttbar-powheg_tree.root"},
      {"w", "w_tree.root"},
  };
}

std::vector<std::pair<Sample, std::string>> nominalInputs(const Options &opts) {
  std::vector<std::pair<Sample, std::string>> inputs;
  for (const auto &sample : samples()) {
    inputs.push_back({sample, opts.nominalDir + "/" + sample.fileName});
  }
  return inputs;
}

std::vector<Variation> variations() {
  return {
      {"jes_up", "JES up", kRed + 1, 2},
      {"jes_down", "JES down", kRed + 1, 2},
      {"jer_up", "JER up", kGreen + 2, 2},
      {"jer_down", "JER down", kGreen + 2, 2},
  };
}

std::vector<std::pair<Sample, std::string>> systematicInputs(
    const Options &opts, const Variation &variation) {
  std::vector<std::pair<Sample, std::string>> inputs;
  for (const auto &sample : samples()) {
    inputs.push_back(
        {sample, opts.systematicsDir + "/" + variation.name + "/" + sample.fileName});
  }
  return inputs;
}

void styleHistogram(TH1D *hist, int color, int lineStyle) {
  hist->SetLineColor(color);
  hist->SetMarkerColor(color);
  hist->SetLineWidth(3);
  hist->SetLineStyle(lineStyle);
  hist->SetFillStyle(0);
  hist->GetXaxis()->SetTitle("fj_{1} p_{T}^{groomed} / fj_{1} p_{T}^{ungroomed}");
  hist->GetYaxis()->SetTitle("Events / bin");
}

void drawJecComparisonPlot(const Options &opts, TH1D *nominal,
                           const std::vector<std::unique_ptr<TH1D>> &systematics,
                           const std::vector<Variation> &variationInfo) {
  gSystem->mkdir(opts.outputDir.c_str(), true);
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);

  styleHistogram(nominal, kAzure + 2, 1);
  nominal->SetTitle("");

  std::vector<std::unique_ptr<TH1D>> ratios;
  for (std::size_t i = 0; i < systematics.size(); ++i) {
    styleHistogram(systematics[i].get(), variationInfo[i].color, variationInfo[i].lineStyle);
    systematics[i]->SetTitle("");
    auto ratio = std::unique_ptr<TH1D>(dynamic_cast<TH1D *>(
        systematics[i]->Clone((variationInfo[i].name + "_over_nominal").c_str())));
    ratio->SetDirectory(nullptr);
    ratio->SetTitle("");
    ratio->Divide(nominal);
    ratio->SetLineColor(variationInfo[i].color);
    ratio->SetMarkerColor(variationInfo[i].color);
    ratio->SetMarkerStyle(20 + static_cast<int>(i));
    ratio->SetMarkerSize(0.75);
    ratio->GetYaxis()->SetTitle("Jet Correction/Nominal");
    ratio->GetYaxis()->SetRangeUser(0.0, 5.0);
    ratios.push_back(std::move(ratio));
  }

  TCanvas canvas("c_pt_ratio_jec", "c_pt_ratio_jec", 700, 700);
  TPad mainPad("mainPad", "mainPad", 0.0, 0.33, 1.0, 1.0);
  TPad ratioPad("ratioPad", "ratioPad", 0.0, 0.03, 1.0, 0.35);
  mainPad.SetRightMargin(0.05);
  mainPad.SetLeftMargin(0.14);
  mainPad.SetBottomMargin(0.03);
  mainPad.SetTopMargin(0.08);
  ratioPad.SetRightMargin(0.05);
  ratioPad.SetLeftMargin(0.14);
  ratioPad.SetTopMargin(0.02);
  ratioPad.SetBottomMargin(0.36);
  mainPad.Draw();
  ratioPad.Draw();

  mainPad.cd();
  double maxY = nominal->GetMaximum();
  for (const auto &hist : systematics) {
    maxY = std::max(maxY, hist->GetMaximum());
  }
  nominal->GetYaxis()->SetRangeUser(0.0, 1.35 * maxY);
  nominal->GetXaxis()->SetLabelSize(0.0);
  for (std::size_t i = 0; i < systematics.size(); ++i) {
    systematics[i]->GetYaxis()->SetRangeUser(0.0, 1.35 * maxY);
    systematics[i]->GetXaxis()->SetLabelSize(0.0);
    systematics[i]->Draw(i == 0 ? "HIST E0" : "HIST E0 SAME");
  }
  nominal->Draw("HIST E0 SAME");

  TLegend legend(0.45, 0.60, 0.93, 0.88);
  legend.SetFillStyle(0);
  legend.SetBorderSize(0);
  legend.AddEntry(nominal, "Nominal MC", "L");
  for (std::size_t i = 0; i < systematics.size(); ++i) {
    legend.AddEntry(systematics[i].get(), variationInfo[i].title.c_str(), "L");
  }
  legend.Draw("SAME");

  TLatex label;
  label.SetNDC();
  label.SetTextFont(62);
  label.SetTextSize(0.055);
  label.DrawLatex(0.14, 0.94, "CMS");
  label.SetTextFont(52);
  label.SetTextSize(0.04);
  label.DrawLatex(0.23, 0.94, "Preliminary");
  label.SetTextFont(42);
  label.SetTextSize(0.04);
  label.DrawLatex(0.7, 0.94, "109.08 fb^{-1} (13.6 TeV)");

  canvas.RedrawAxis();

  ratioPad.cd();
  ratios[0]->GetXaxis()->SetTitle("fj_{1} p_{T}^{groomed} / fj_{1} p_{T}^{ungroomed}");
  ratios[0]->GetXaxis()->SetTitleSize(0.12);
  ratios[0]->GetXaxis()->SetLabelSize(0.10);
  ratios[0]->GetYaxis()->SetTitleSize(0.085);
  ratios[0]->GetYaxis()->SetLabelSize(0.08);
  ratios[0]->GetYaxis()->SetTitleOffset(0.65);
  ratios[0]->GetYaxis()->SetNdivisions(505);
  ratios[0]->Draw("P E0");
  for (std::size_t i = 1; i < ratios.size(); ++i) {
    ratios[i]->Draw("P E0 SAME");
  }

  TLine line(opts.ratioMin, 1.0, opts.ratioMax, 1.0);
  line.SetLineColor(kRed);
  line.SetLineWidth(2);
  line.Draw("SAME");
  canvas.RedrawAxis();

  const std::string png = opts.outputDir + "/fj1_sdpt_over_pt_nominal_vs_jec.png";
  const std::string pdf = opts.outputDir + "/fj1_sdpt_over_pt_nominal_vs_jec.pdf";
  canvas.Print(png.c_str());
  canvas.Print(pdf.c_str());
}

void writeOutput(const Options &opts, TH1D *nominal,
                 const std::vector<std::unique_ptr<TH1D>> &systematics) {
  const std::string outputPath = opts.outputDir + "/fj1_sdpt_over_pt_histograms.root";
  TFile output(outputPath.c_str(), "RECREATE");
  nominal->Write("nominal_mc");
  for (const auto &hist : systematics) {
    hist->Write(hist->GetName());
  }
  output.Close();
}

}  // namespace

int main(int argc, char **argv) {
  try {
    const Options opts = parseOptions(argc, argv);
    gSystem->mkdir(opts.outputDir.c_str(), true);

    auto nominal = makeCombinedHistogram(
        "nominal_mc", "Nominal MC;fj_{1} p_{T}^{SD} / fj_{1} p_{T};Events / bin",
        opts, nominalInputs(opts));
    std::vector<std::unique_ptr<TH1D>> systematics;
    for (const auto &variation : variations()) {
      systematics.push_back(makeCombinedHistogram(
          variation.name,
          variation.title + ";fj_{1} p_{T}^{SD} / fj_{1} p_{T};Events / bin",
          opts, systematicInputs(opts, variation)));
    }

    const auto variationInfo = variations();
    writeOutput(opts, nominal.get(), systematics);
    drawJecComparisonPlot(opts, nominal.get(), systematics, variationInfo);

    std::cout << "Done.\n"
              << "  Nominal integral: " << nominal->Integral() << "\n"
              << "  JES up integral: " << systematics[0]->Integral() << "\n"
              << "  JES down integral: " << systematics[1]->Integral() << "\n"
              << "  JER up integral: " << systematics[2]->Integral() << "\n"
              << "  JER down integral: " << systematics[3]->Integral() << "\n"
              << "  Output directory: " << opts.outputDir << "\n";
  } catch (const std::exception &err) {
    std::cerr << "Error: " << err.what() << "\n";
    return 1;
  }
  return 0;
}
