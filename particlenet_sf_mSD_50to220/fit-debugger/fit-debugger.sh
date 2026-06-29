wpmin=0.944
wpmax=1.00

year=2017

ptmin=200
ptmax=300

echo "============ DEBUG MODE TEST RUN ============"
echo "===== Step 1: MultiDimFit with snapshot ====="
combine -M MultiDimFit -m 125 ../fitdir/datacard_particlenet_tt1l_w_${wpmin}to${wpmax}_${year}_pt${ptmin}to${ptmax}.root \
        --algo=singles \
        --robustFit=1 \
        --cminDefaultMinimizerTolerance 5. \
	--saveWorkspace

echo "=== Step 2: FitDiagnostics without snapshot ==="
combine -M FitDiagnostics -m 125 ../fitdir/datacard_particlenet_tt1l_w_${wpmin}to${wpmax}_${year}_pt${ptmin}to${ptmax}.root \
        --saveShapes \
        --saveWithUncertainties \
        --robustFit=1 \
        --ignoreCovWarning \
        --cminDefaultMinimizerTolerance 5. \
	2>&1 | tee fitdiag.log


echo "=== Step 2: FitDiagnostics using snapshot ==="
combine -M FitDiagnostics -m 125 higgsCombineTest.MultiDimFit.mH125.root \
        --snapshotName MultiDimFit \
	--saveShapes \
        --saveWithUncertainties \
        --robustFit=1 \
	--ignoreCovWarning \
        --cminDefaultMinimizerTolerance 5.
#	-n _fromSnapshot

mv higgsCombineTest.MultiDimFit.mH125.root \
        DEBUG_multidimfit_particlenet_tt1l_w_${wpmin}to${wpmax}_${year}_pt${ptmin}to${ptmax}.root
mv fitDiagnosticsTest.root \
        DEBUG_fitdiagnostics_particlenet_tt1l_w_${wpmin}to${wpmax}_${year}_pt${ptmin}to${ptmax}.root

#combine -M MultiDimFit -m 125 ../fitdir/datacard_particlenet_tt1l_w_${wpmin}to${wpmax}_${year}_pt${ptmin}to${ptmax}.root \
#        --redefineSignalPOIs SF_tp2 \
#        --algo=grid --points 80 \
#        --setParameterRanges SF_tp2=0.3,1.7 \
#        --robustFit=1 -n _scan

#mv higgsCombine_scan.MultiDimFit.mH125.root \
#        DEBUG_SFtp2_multidimfit_particlenet_tt1l_w_${wpmin}to${wpmax}_${year}_pt${ptmin}to${ptmax}.root
mv higgsCombineTest.FitDiagnostics.mH125.root \
        DEBUG_multidimfitdiagnostics_particlenet_tt1l_w_${wpmin}to${wpmax}_${year}_pt${ptmin}to${ptmax}.root

#plot1DScan.py DEBUG_SFtp2_multidimfit_particlenet_tt1l_w_${wpmin}to${wpmax}_${year}_pt${ptmin}to${ptmax}.root \
#        --POI SF_tp2 --output scan_SFtp2

echo "=============== DEBUG RUN ENDS =============="
scp -r ../fit-debugger /eos/user/k/kparida/W_tagging_SF/
