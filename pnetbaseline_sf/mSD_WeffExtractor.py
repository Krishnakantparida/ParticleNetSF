import ROOT
import re
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import os
import ctypes
from collections import OrderedDict


root_file = ['fitdir/fitdiagnostics_pnetbaseline_tt1l_w_0.00to0.45_2024_pt200to800.root']

f = []
tree = []

results = []
nPoints = len(root_file)
WP_info = []

binMin = 50
binMax = 130
nBins = 16
binSize = int((binMax - binMin) / nBins)

def get_graph_yield(graph):
	n = graph.GetN()
	Hist_Data = ROOT.TH1F("data_hist", "", n, 0, n)
	for i in range(n):
		x = ctypes.c_double(0.0)
		y = ctypes.c_double(0.0)
		graph.GetPoint(i, x, y)
		Hist_Data.SetBinContent(i+1, y)
	return Hist_Data.Integral()
	#return graph.Integral()

def get_hist_yield(hist):
	err = ctypes.c_double(0.0)
	integral = hist.IntegralAndError(1, hist.GetNbinsX(), err)
	return integral, err.value

for i in range(nPoints):
    # --- Extract ranges from filename ---
    # Regex for WP range (w_xxxToYYY)
    wp_match = re.search(r'w_(\d+\.\d+)to(\d+\.\d+)', root_file[i])
    if wp_match:
        wp_low, wp_high = map(float, wp_match.groups())
    else:
        wp_low, wp_high = None, None

    print("WP range: "+str(wp_low)+' - '+str(wp_high))
    WP_info.append(tuple([wp_low, wp_high]))

    f.append(ROOT.TFile.Open(root_file[i], 'read'))
    tree.append(f[i].Get('shapes_fit_s'))
    pass_Hist = tree[i].Get('pass')
    fail_Hist = tree[i].Get('fail')

    # Data efficiency calculations
    Npass_data = get_graph_yield(pass_Hist.Get('data'))
    Nfail_data = get_graph_yield(fail_Hist.Get('data'))

    # Background Statistics
    Npass_bkg = pass_Hist.Get('total_background').Integral()
    Nfail_bkg = fail_Hist.Get('total_background').Integral()

    Ntotal_data = (Npass_data - Npass_bkg) + (Nfail_data - Nfail_bkg)

    eff_data = (Npass_data - Npass_bkg) / Ntotal_data

    #Ntotal_data = Npass_data + Nfail_data
    #eff_data = Npass_data / Ntotal_data

    # Error in data efficiency calculations
    eff_dataErr = eff_data * ((1/(Npass_data - Npass_bkg)) + (1/Ntotal_data))**0.5
    #eff_dataErr = eff_data * ((1/Npass_data) + (1/Ntotal_data))**0.5

    # MC efficiency calculations
    Npass_MC, pass_MCErr = get_hist_yield(pass_Hist.Get('tp2'))
    Nfail_MC, fail_MCErr = get_hist_yield(fail_Hist.Get('tp2'))

    Ntotal_MC = Npass_MC + Nfail_MC
    eff_MC = Npass_MC / Ntotal_MC

    # Error in MC efficiency calculations
    total_MCErr = (pass_MCErr**2 + fail_MCErr**2)**0.5
    eff_MCErr = eff_MC * ((pass_MCErr/Npass_MC)**2 + (total_MCErr/Ntotal_MC)**2)**0.5

    # SF and error calculations
    SF = eff_data / eff_MC
    SFErr = SF * ((eff_dataErr/eff_data)**2 + (eff_MCErr/eff_MC)**2)**0.5

    # printing the obtained values
    print("Data Statistics")
    print("Npass: ", Npass_data, "\tNfail: ", Nfail_data, "\n")

    print("Background Statistics")
    print("Npass: ", Npass_bkg, "\tNfail: ", Nfail_bkg, "\n")

    print("Simulation Statistics")
    print("Npass: ", Npass_MC, "\tNfail: ", Nfail_MC, "\n")

    print("W-tagging eff (data)       = "+str(eff_data)+" +/- "+str(eff_dataErr))
    print("W-tagging eff (simulation) = "+str(eff_MC)+" +/- "+str(eff_MCErr))
    print("SF (Data/Simulation)       = "+str(SF)+" +/- "+str(SFErr))

    print()

    # Extracting from 'data'
    data_Hist = pass_Hist.Get('data')
    MC_Hist = pass_Hist.Get('tp2')

    print(data_Hist)
    print(MC_Hist)

    if MC_Hist:
        h_massMC = ROOT.TH1F("h_massMC","", 16, 50, 130)
        for i in range(1,nBins+1):
            count = MC_Hist.GetBinContent(i)
            mass = binMin + (i - 0.5) * binSize
            if count > 0:
                h_massMC.Fill(mass, count)

        fitMC = ROOT.TF1("fit_MC","gaus", binMin, binMax)
        amp0MC = h_massMC.GetMaximum()
        mean0MC = h_massMC.GetMean()
        sigma0MC = h_massMC.GetRMS()

        fitMC.SetParameters(amp0MC, mean0MC, sigma0MC)
        h_massMC.Fit(fitMC,"SQ")
        results.append({
			"Histogram": "MC",
			"mass_peak": fitMC.GetParameter(1),
			"mass_peakErr": fitMC.GetParError(1),
			"sigma": fitMC.GetParameter(2)/2,
			"sigmaErr":fitMC.GetParError(2)/2
            })

    if data_Hist:
        h_massData = ROOT.TH1F("h_massData","", 16, 50, 130)
        amp0D = h_massMC.GetMaximum()
        mean0D = h_massMC.GetMean()
        sigma0D = h_massMC.GetRMS()

        fitMC.SetParameters(amp0D, mean0D, sigma0D)
        n = data_Hist.GetN()
        for i in range(n):
            x = ctypes.c_double(0.0)
            y = ctypes.c_double(0.0)

            data_Hist.GetPoint(i, x, y)
            mass = binMin + (x.value + 0.5) * binSize
            if y.value > 0.0:
                h_massData.Fill(mass, y.value)

        fitData = ROOT.TF1("fit_Data","gaus", binMin, binMax)
        h_massData.Fit(fitData,"SQ")

        results.append({
			"Histogram": "Data",
			"mass_peak": fitData.GetParameter(1),
			"mass_peakErr": fitData.GetParError(1)/2,
			"sigma": fitData.GetParameter(2)/2,
			"sigmaErr":fitData.GetParError(2)/4
            })

    # Data/Simulation
    results.append({
			"Histogram": "Data/MC",
			"mass_peak": fitData.GetParameter(1)/fitMC.GetParameter(1),
			"mass_peakErr": (fitData.GetParameter(1)/fitMC.GetParameter(1)) * ((fitData.GetParError(1)/fitData.GetParameter(1))**2 + (fitMC.GetParError(1)/fitMC.GetParameter(1))**2)**0.5,
			"sigma": (fitData.GetParameter(2))/fitMC.GetParameter(2),
			"sigmaErr": ((fitData.GetParameter(2)/4)/fitMC.GetParameter(2)) * (((fitData.GetParError(2))/fitData.GetParameter(2))**2 + (fitMC.GetParError(2)/fitMC.GetParameter(2))**2)**0.5
            })

# Convert to pandas DataFrame
df = pd.DataFrame(results)

print(df)
