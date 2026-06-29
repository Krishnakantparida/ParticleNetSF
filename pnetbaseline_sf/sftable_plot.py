import ROOT
import re
import pandas as pd
import matplotlib.pyplot as plt
from collections import OrderedDict


root_file = ['fitdir/fitdiagnostics_pnetbaseline_tt1l_w_0.00to0.45_2024_pt200to300.root',
             'fitdir/fitdiagnostics_pnetbaseline_tt1l_w_0.00to0.45_2024_pt300to400.root', 
             'fitdir/fitdiagnostics_pnetbaseline_tt1l_w_0.00to0.45_2024_pt400to600.root',
             'fitdir/fitdiagnostics_pnetbaseline_tt1l_w_0.00to0.45_2024_pt600to800.root',
             'fitdir/fitdiagnostics_pnetbaseline_tt1l_w_0.00to0.45_2024_pt200to800.root']

pT_info = []
WP_info = []
purity = [r"$\tau_{21} < 0.45$"]
n_points = len(root_file)

f = []
tree = []
n_entries = []

# SF data lists
mean = []
err = []
loerr = []

marker_styles = [20, 21]
marker_colors = [ROOT.kBlack, ROOT.kBlue+1]
WP_labels = []

def fmt(val, up, down):
	return (val, up, down)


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
	err.append(tree[i].FindLeaf('SF_tp2Err').GetValue())
	loerr.append(tree[i].FindLeaf('SF_tp2LoErr').GetValue())
	print(mean[i], err[i], loerr[i])
	
	WP_labels.append(purity[i//5])


# creating table for the SFs based on WP and pT bins
print(mean)
print(err)
print(loerr)
table_data = OrderedDict([
	(r"WP ($\tau_{21}$)", purity),
	("%d < pT < %d"%(pT_info[0]['pt_low'], pT_info[0]['pt_high']), [fmt(mean[0], err[0], loerr[0]) for i in range(len(purity))]),
	("%d < pT < %d"%(pT_info[1]['pt_low'], pT_info[1]['pt_high']), [fmt(mean[1], err[1], loerr[1]) for i in range(len(purity))]),
	("%d < pT < %d"%(pT_info[2]['pt_low'], pT_info[2]['pt_high']), [fmt(mean[2], err[2], loerr[2]) for i in range(len(purity))]),
	("%d < pT < %d"%(pT_info[3]['pt_low'], pT_info[3]['pt_high']), [fmt(mean[3], err[3], loerr[3]) for i in range(len(purity))]),
    ("%d < pT < %d"%(pT_info[4]['pt_low'], pT_info[4]['pt_high']), [fmt(mean[4], err[4], loerr[4]) for i in range(len(purity))])
])

df = pd.DataFrame.from_dict(table_data, orient='columns')
df = df.transpose()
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
plt.savefig("PNetBaselineSF_W_2017_table.pdf", bbox_inches='tight')
plt.close()

print("Saved: PNetBaselineSF_W_2017_table.pdf")


canvas = ROOT.TCanvas("c", "CMS Plot", 800, 800)
frame = canvas.DrawFrame(
    150, 0.45,             # xmin, ymin
    850, 1.25,          # xmax, ymax
    ";pT-(AK8 jet) [GeV];E_{Data}/E_{MC}"
)

graphs = []

#graph = ROOT.TGraphAsymmErrors(n_points)

for i in range(n_points):
	graph = ROOT.TGraphAsymmErrors(1)
	graph.SetPoint(i, pT_info[i]['pt_center'], mean[i])
	graph.SetPointError(i, pT_info[i]['pt_err_low'], pT_info[i]['pt_err_high'], loerr[i], err[i])

	graph.SetMarkerStyle(marker_styles[i//4])
	graph.SetMarkerSize(1.5)
	graph.SetMarkerColor(marker_colors[i//4])
	graph.SetLineColor(marker_colors[i//4])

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
lumi_label.DrawLatex(0.60, 0.91, "109.08 fb^{-1} (13.6 TeV)")

# Year and tagger info
info_label = ROOT.TLatex()
info_label.SetNDC()
info_label.SetTextFont(42)
info_label.SetTextSize(0.03)
info_label.DrawLatex(0.15, 0.80, "Year: 2024")
info_label.DrawLatex(0.15, 0.76, "Tagger: W-Baseline")

#Legend title
legend_title = ROOT.TLatex()
legend_title.SetNDC()
legend_title.SetTextFont(42)
legend_title.SetTextSize(0.035)
legend_title.SetTextAlign(2)
legend_title.DrawLatex(0.62, 0.87, r"WP~(\tau_{21})")

#Legend for working points
legend = ROOT.TLegend(0.6, 0.70, 0.87, 0.85)
legend.SetTextFont(42)
legend.SetTextSize(0.035)

for graph, label in zip(graphs[::4], WP_labels[::4]):
	legend.AddEntry(graph, label, "pe")
	
legend.Draw()

canvas.Update()
canvas.SaveAs("PNetBaselineSF_W_2017_plot.png")
