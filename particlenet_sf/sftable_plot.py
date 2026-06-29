import ROOT
import re
import pandas as pd
import matplotlib.pyplot as plt
from collections import OrderedDict


root_file = ['fitdir/fitdiagnostics_particlenet_tt1l_w_0.709to1.00_2017_pt200to300.root',
	     'fitdir/fitdiagnostics_particlenet_tt1l_w_0.944to1.00_2017_pt200to300.root',
	     'fitdir/fitdiagnostics_particlenet_tt1l_w_0.978to1.00_2017_pt200to300.root',
	     'fitdir/fitdiagnostics_particlenet_tt1l_w_0.709to1.00_2017_pt300to400.root',
             'fitdir/fitdiagnostics_particlenet_tt1l_w_0.944to1.00_2017_pt300to400.root',
             'fitdir/fitdiagnostics_particlenet_tt1l_w_0.978to1.00_2017_pt300to400.root', 
	     'fitdir/fitdiagnostics_particlenet_tt1l_w_0.709to1.00_2017_pt400to800.root',
             'fitdir/fitdiagnostics_particlenet_tt1l_w_0.944to1.00_2017_pt400to800.root',
             'fitdir/fitdiagnostics_particlenet_tt1l_w_0.978to1.00_2017_pt400to800.root']

pT_info = []
WP_info = []
mistag_rate = ["5.0%", "1.0%", "0.5%"]
n_points = len(root_file)

f = []
tree = []
n_entries = []

# SF data lists
mean = []
err = []
loerr = []

marker_styles = [20, 21, 22]
marker_colors = [ROOT.kBlack, ROOT.kBlue+1, ROOT.kRed+1]
WP_labels = []

def fmt(val, up, down):
	return "{0:.3f}$^{{+{1:.3f}}}$$_{{-{2:.3f}}}$".format(val, up, down)


# extracting WP, pT bins and SF from the root files
for i in range(n_points):
	# --- Extract ranges from filename ---
	# Regex for WP range (w_xxxToYYY)
	wp_match = re.search(r'w_(\d+\.\d+)to(\d+\.\d+)', root_file[i])
	if wp_match:
    		wp_low, wp_high = map(float, wp_match.groups())
	else:
    		wp_low, wp_high = None, None

	# Regex for pT range (ptXXXtoYYY)
	pt_match = re.search(r'pt(\d+)to(\d+)', root_file[i])
	if pt_match:
		pt_low, pt_high = map(float, pt_match.groups())
		pt_center = 0.5 * (pt_low + pt_high)
		pt_err_low = pt_center - pt_low
		pt_err_high = pt_high - pt_center
	else:
		pt_low, pt_high, pt_center, pt_err_low, pt_err_high = None, None, None, None, None

	print("WP range:", wp_low, '-', wp_high)
	print("pT range:", pt_low, '-', pt_high, "center=", pt_center, "errors=", pt_err_low, pt_err_high)
	WP_info.append(tuple([wp_low, wp_high]))
	pT_info.append({'pt_low'     : pt_low,
			'pt_high'    : pt_high,
			'pt_center'  : pt_center,
			'pt_err_low' : pt_err_low,
			'pt_err_high': pt_err_high})
	

	# extracting SF for obtained pT ranges and WP
	f.append(ROOT.TFile.Open(root_file[i], 'read'))
	tree.append(f[i].Get('tree_fit_sb'))
	n_entries.append(tree[i].GetEntry(0))

	mean.append(tree[i].FindLeaf('SF_tp2').GetValue())
	UpperError = min([tree[i].FindLeaf('SF_tp2HiErr').GetValue(), tree[i].FindLeaf('SF_tp2Err').GetValue()])
	err.append(UpperError)
	loerr.append(tree[i].FindLeaf('SF_tp2LoErr').GetValue())
	print(mean[i], err[i], loerr[i])
	
	WP_labels.append(str(str(wp_low)+" ("+mistag_rate[i%3]+")"))


# creating table for the SFs based on WP and pT bins
print(type(WP_info[0][0]))
table_data = OrderedDict([
	("WP (mistag rate)", ["%0.3f (%s)"%(WP_info[j][0], mistag_rate[j]) for j in range(len(mistag_rate)-1,-1,-1)]),
	("%d < pT < %d"%(pT_info[0]['pt_low'], pT_info[0]['pt_high']), [fmt(mean[i], err[i], loerr[i]) for i in range(len(mistag_rate)-1,-1,-1)]),
	("%d < pT < %d"%(pT_info[3]['pt_low'], pT_info[3]['pt_high']), [fmt(mean[3+i], err[3+i], loerr[3+i]) for i in range(len(mistag_rate)-1,-1,-1)]),
        ("%d < pT < %d"%(pT_info[6]['pt_low'], pT_info[6]['pt_high']), [fmt(mean[6+i], err[6+i], loerr[6+i]) for i in range(len(mistag_rate)-1,-1,-1)]),
])

df = pd.DataFrame.from_dict(table_data, orient='columns')
print(df)
fig, ax = plt.subplots(figsize=(14, 3))
ax.axis('off')


table = ax.table(
    cellText=df.values,
    colLabels=df.columns,
    cellLoc='center',
    loc='center'
)

# -----------------------------
# Styling (HEP/paper style)
# -----------------------------
table.auto_set_font_size(False)
table.set_fontsize(12)
table.scale(1.3, 1.8)

# Bold header
for (row, col), cell in table.get_celld().items():
    if row == 0:
        cell.set_text_props(weight='bold')

# -----------------------------
# Save as PDF
# -----------------------------
plt.savefig("ParticleNetSF_W_2017_table.pdf", bbox_inches='tight')
plt.close()

print("Saved: ParticleNetSF_W_2017_table.pdf")


canvas = ROOT.TCanvas("c", "CMS Plot", 800, 800)
frame = canvas.DrawFrame(
    100, 0.6,             # xmin, ymin
    900, 2.0,          # xmax, ymax
    ";pT-(AK8 jet) [GeV];E_{Data}/E_{MC}"
)

graphs = []

#graph = ROOT.TGraphAsymmErrors(n_points)

for i in range(n_points):
	graph = ROOT.TGraphAsymmErrors(1)
	graph.SetPoint(i, pT_info[i]['pt_center'], mean[i])
	graph.SetPointError(i, pT_info[i]['pt_err_low'], pT_info[i]['pt_err_high'], loerr[i], err[i])

	graph.SetMarkerStyle(marker_styles[i%3])
	graph.SetMarkerSize(1.5)
	graph.SetMarkerColor(marker_colors[i%3])
	graph.SetLineColor(marker_colors[i%3])

	graphs.append(graph)

for graph in graphs:
	graph.Draw("P SAME")

# CMS Preliminary label
cms_label = ROOT.TLatex()
cms_label.SetNDC()
cms_label.SetTextFont(62)
cms_label.SetTextSize(0.04)
cms_label.DrawLatex(0.10, 0.91, "CMS Preliminary")

# Luminosity and energy
lumi_label = ROOT.TLatex()
lumi_label.SetNDC()
lumi_label.SetTextFont(42)
lumi_label.SetTextSize(0.035)
lumi_label.DrawLatex(0.65, 0.91, "41.53 fb^{-1} (13 TeV)")

# Year and tagger info
info_label = ROOT.TLatex()
info_label.SetNDC()
info_label.SetTextFont(42)
info_label.SetTextSize(0.03)
info_label.DrawLatex(0.15, 0.80, "Year: 2017")
info_label.DrawLatex(0.15, 0.76, "Tagger: WVsQCD")

#Legend title
legend_title = ROOT.TLatex()
legend_title.SetNDC()
legend_title.SetTextFont(42)
legend_title.SetTextSize(0.035)
legend_title.SetTextAlign(2)
legend_title.DrawLatex(0.62, 0.87, "WP (mistag rate)")

#Legend for working points
legend = ROOT.TLegend(0.6, 0.70, 0.87, 0.85)
legend.SetTextFont(42)
legend.SetTextSize(0.035)

for graph, label in zip(graphs[:3], WP_labels[:3]):
	legend.AddEntry(graph, label, "pe")
	
legend.Draw()

canvas.Update()
canvas.SaveAs("ParticleNetSF_W_2017_plot.png")
