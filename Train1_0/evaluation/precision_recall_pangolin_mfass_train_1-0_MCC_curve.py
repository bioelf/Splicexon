import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import pickle
import math
from sklearn import metrics

############################# function #####################################

def calculatePrecisionRecall(probFrameExt, thr, debug=0, decision=False, output_path=None ):
    tp = fn = fp = tn = 0
    cc = 0  # count of considered variants (non-NaN probSum)
    decisionVec = ['n/a']*len(probFrameExt)  # to store decisions if needed

    for ii in range(len(probFrameExt)):
        # probFrameExt: columns [?, prob1, prob2, label]
        probMax = np.max(np.abs(probFrameExt[ii, 1:3]))
        resultVal = probFrameExt[ii, 3]
        probSum = np.sum(probFrameExt[ii, 1:3])

        if not np.isnan(probSum):
            # decision based on threshold
            if probMax >= thr:
                # "positive" decision
                cc += 1
                if not np.isnan(resultVal):
                    if resultVal == 1:
                        tp += 1
                        decisionVec[ii] = 'TP'
                    else:
                        fp += 1
                        decisionVec[ii] = 'FP'
            else:
                # "negative" decision
                if not np.isnan(resultVal):
                    if resultVal == 1:
                        fn += 1
                        decisionVec[ii] = 'FN'
                    else:
                        tn += 1
                        decisionVec[ii] = 'TN'

    # safe divisions
    precision = np.nan
    recall = np.nan
    fpr = np.nan

    if (tp + fp) > 0:
        precision = np.float64(tp) / np.float64(tp + fp)

    if (tp + fn) > 0:
        recall = np.float64(tp) / np.float64(tp + fn)

    if (fp + tn) > 0:
        fpr = np.float64(fp) / np.float64(fp + tn)

    # F1 (not returned, but useful in debug)
    F1 = np.nan
    if not np.isnan(precision) and not np.isnan(recall) and (precision + recall) > 0:
        F1 = (2 * precision * recall) / (precision + recall)

    # MCC
    MCC = np.nan
    denom = (tp + fp) * (tp + fn) * (tn + fp) * (tn + fn)
    if denom > 0:
        MCC = (tp * tn - fp * fn) / math.sqrt(denom)

    if debug:
        print(
            f"thr: {thr:.3f} | tp: {tp}, tn: {tn}, fp: {fp}, fn: {fn}, "
            f"precision: {precision}, recall: {recall}, F1: {F1}, MCC: {MCC}"
        )

    if decision and output_path is not None:
        # Convert numpy array to DataFrame and add decision vector
        result_df = pd.DataFrame(probFrameExt)
        result_df['Decision'] = decisionVec
        # Save to Excel
        result_df.to_excel(output_path, index=False)
        print(f"Saved results with decisions to: {output_path}")


    # now we also return MCC
    return precision, recall, fpr, MCC

##########################################################################

dataProcessFlag = 1
savingFlag = 1

if dataProcessFlag:
    # read raw Pangolin output
    outputFrame = pd.read_excel(
        "...your_working_directory/MFASS_all_train1.0_trainingcleared_output.xlsx",
        sheet_name="all")

    # select columns: [index?, prob1, prob2, label]
    # adjust indices if needed
    probFrameExt = outputFrame.iloc[:, [5, 10, 12, 7]] #mfassdataset
    # probFrameExt = outputFrame.iloc[:, [1, 19, 21,13]] #org
    # probFrameExt = outputFrame.iloc[:, [1, 10, 12, 4]] #train01
    # save intermediate CSV
    probFrameExt.to_csv(
        "...your_working_directory/resultFrame_pang_train1.0_mfass_all.csv",
        index=False,
    )

else:
    csvFilePath = "...your_working_directory/resultFrame_pang_train01_mfass_all.csv"
    probFrameExt = pd.read_csv(csvFilePath)

# convert to numpy
probFrameExt_np = probFrameExt.to_numpy()

# thresholds
thrVec = np.linspace(0, 0.89, 100)

precisionVec = [0.0] * len(thrVec)
recallVec = [0.0] * len(thrVec)
fprVec = [0.0] * len(thrVec)
mccVec = [np.nan] * len(thrVec)

for ii, thr in enumerate(thrVec):
    precisionVec[ii], recallVec[ii], fprVec[ii], mccVec[ii] = calculatePrecisionRecall(
        probFrameExt_np, thr
    )
    if ii % 10 == 0:
        print(f"{ii/len(thrVec)*100:.1f}% done")

# save P/R vectors if desired
if savingFlag:
    with open("pang_mfassdata_all_train01_p_data.pkl", "wb") as f:
        pickle.dump(precisionVec, f)

    with open("ppang_mfassdata_all_train01_r_data.pkl", "wb") as f:
        pickle.dump(recallVec, f)

    with open("ppang_mfassdata_all_train01_m_data.pkl", "wb") as f:
        pickle.dump({'mcc': mccVec, 'thr': thrVec}, f)
    
        
# convert to numpy arrays
precisionVec_nd = np.array(precisionVec, dtype=float)
recallVec_nd = np.array(recallVec, dtype=float)
fprVec_nd = np.array(fprVec, dtype=float)
mccVec_nd = np.array(mccVec, dtype=float)

# filter out NaNs for AUC computations
mask_valid_pr = ~np.isnan(precisionVec_nd) & ~np.isnan(recallVec_nd)
mask_valid_roc = ~np.isnan(fprVec_nd) & ~np.isnan(recallVec_nd)

# PR AUC
auc_pr = metrics.auc(recallVec_nd[mask_valid_pr], precisionVec_nd[mask_valid_pr])
print("PR AUC:", auc_pr)

# ROC AUC (optional)
if np.sum(mask_valid_roc) > 1:
    auc_roc = metrics.auc(fprVec_nd[mask_valid_roc], recallVec_nd[mask_valid_roc])
    print("ROC AUC:", auc_roc)

# ====== Optimal threshold based on F1 (still) ======
f1Vec = np.full_like(precisionVec_nd, np.nan)
valid_f1 = (precisionVec_nd + recallVec_nd) > 0
f1Vec[valid_f1] = 2 * precisionVec_nd[valid_f1] * recallVec_nd[valid_f1] / (
    precisionVec_nd[valid_f1] + recallVec_nd[valid_f1]
)

optIdx_F1 = np.nanargmax(f1Vec)
optThr_F1 = thrVec[optIdx_F1]
print(f"Optimal threshold (max F1) = {optThr_F1} (F1 = {f1Vec[optIdx_F1]})")

# ====== Optional: optimal threshold based on MCC ======
optIdx_MCC = np.nanargmax(mccVec_nd)
optThr_MCC = thrVec[optIdx_MCC]
print(f"Optimal threshold (max MCC) = {optThr_MCC} (MCC = {mccVec_nd[optIdx_MCC]})")

# print metrics at optimal thresholds
print("Metrics at optimal F1 threshold:")
calculatePrecisionRecall(probFrameExt_np, optThr_F1, debug=1)

print("Metrics at optimal MCC threshold:")
calculatePrecisionRecall(probFrameExt_np, optThr_MCC, debug=1)

print("Metrics at specific threshold 0.5:")
calculatePrecisionRecall(probFrameExt_np, 0.5, debug=1)


print(f"Metrics at optimal MCC threshold: {optThr_MCC}")
calculatePrecisionRecall(
    probFrameExt_np, 
    optThr_MCC, 
    # 0.5,
    debug=1, 
    # decision=True,
    # output_path="...your_working_directory/pang_org_val_test_with_decisions_tresh0.5.xlsx"
)

# ====== Plots ======

# Precision–Recall curve (linear)
plt.figure(1)
plt.plot(recallVec_nd, precisionVec_nd)
plt.xlabel("Recall")
plt.ylabel("Precision")
plt.xlim([0, 1])
plt.ylim([0, 1])
plt.title("Precision-Recall Curve (linear scale)")
plt.show()

# Precision–Recall curve (log Y)
plt.figure(2)
plt.semilogy(recallVec_nd, precisionVec_nd)
plt.xlabel("Recall")
plt.ylabel("Precision")
plt.yticks([0.1, 0.3, 0.6, 1.0])
plt.title("Precision-Recall Curve (log Y scale)")
plt.savefig("pang_mfassdata_all_train01_PRcurve.pdf")
plt.show()

# ====== NEW: MCC vs Threshold curve ======
plt.figure(3)
plt.plot(thrVec, mccVec_nd)
plt.xlabel("Threshold")
plt.ylabel("MCC")
plt.ylim([0, 1])
plt.title("MCC vs Threshold")
plt.savefig("pang_mfassdata_all_train01_MCCcurve.pdf")
plt.show()
