import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import pickle
import math
from sklearn import metrics
############################# function #####################################

def calculatePrecisionRecall (probFrameExt, thr, debug=0):
    tp = 0
    fn = 0
    fp = 0
    tn = 0
    cc = 0

    for ii in range(len(probFrameExt)):

        probVal = probFrameExt[ii,1]
        resultVal = probFrameExt[ii,2]
        
        if not np.isnan(probVal):

         # if (sum(list(probFrameExt.iloc[ii,1:5])) >= thr):
            if probVal >= thr:
                # true decision
                # discard if NaN
                cc += 1
                if not np.isnan(resultVal) :
                    if resultVal==1 :
                        # true positive
                        tp +=1
                    else:
                        # false positive
                        fp +=1

            else:
                # false decision
                # discard if NaN
               if not np.isnan(resultVal) :
                    if resultVal==1 :
                        # false negative
                        fn +=1
                    else:
                        # true negative
                        tn +=1
    
    # to calculate division by zero as infinity
    precision = np.float64(tp)/np.float64(tp+fp)
    recall = np.float64(tp)/np.float64(tp+fn)
    fpr =fp/(fp+tn)

    if debug:
        F1=(2*precision*recall)/(precision+recall)
        MCC=(tp*tn-fp*fn)/math.sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn))
        print(f"tp : {tp}, tn : {tn}, fp : {fp}, fn : {fn}, precision : {precision}, recall : {recall}, F1 :{F1}, MCC: {MCC}")

    return precision, recall, fpr   
    # precision = tp/(tp+fp)
    # recall = tp/(tp+fn)
           

##########################################################################

savingFlag=1
dataProcessFlag = 1


if dataProcessFlag:

    outputFrame = pd.read_excel ("...your_working_directory/output_spliceformer_mfassdata_all.xlsx", sheet_name='All')
    #snvListFrame = pd.read_excel ("...your_working_directory/snv_list.xlsx", sheet_name='snv_list')

    probFrameExt       = outputFrame.iloc[:, [0, 1, 26]]

   
    # # save csv file
    probFrameExt.to_csv('/...your_working_directory/output_spliceformer_mfassdata_all.csv')

else:
    csvFilePath  = '/home/ufuk/ws/python/ws/elif_python/phd/precision_recall/Spliceformer/Code/output_spliceformer_mfassdata_all.csv'
    probFrameExt = pd.read_csv(csvFilePath) 
    probFrameExt = probFrameExt.drop(probFrameExt.columns[0], axis=1)


probFrameExt_np = pd.DataFrame(probFrameExt).to_numpy()


thrVec = np.linspace(0, .95, 100)
# thrVec = [0.5, 0.7]
precisionVec = [0] * len(thrVec)
recallVec = [0] * len(thrVec)
fprVec = [0] * len(thrVec)

# 

for ii in range(len(thrVec)):
    precisionVec[ii], recallVec[ii], fprVec[ii] = calculatePrecisionRecall(probFrameExt_np, thrVec[ii])
    if ii % 10 == 0:
        print(ii/len(thrVec)*100)


# Saving the objects:
if savingFlag:

    f = open('spliceformer_mfass_downstream_p_data.pkl', 'wb')
    pickle.dump(precisionVec, f)
    f.close()

    f = open('spliceformer_mfass_downstream_r_data.pkl', 'wb')
    pickle.dump(recallVec, f)
    f.close()

auc=metrics.auc(fprVec, recallVec)
print ("auc:" + str(auc))


# Saving the objects:
distVec = np.array(len(precisionVec))

precisionVec_nd = np.array(precisionVec)
recallVec_nd = np.array(recallVec)

distVec = (recallVec_nd-precisionVec_nd)**2

minThrInx = np.nanargmin(distVec)

minThr = thrVec[minThrInx]
print(f"optimal thr = {minThr}")

calculatePrecisionRecall(probFrameExt_np, minThr, 1)

plt.figure(1)
plt.plot(recallVec, precisionVec)
plt.xlabel("Recall")
plt.ylabel("Precision")
plt.xlim([0,1])
plt.ylim([0,1])
plt.show()

plt.figure(2)
plt.semilogy(recallVec, precisionVec)
plt.xlabel("Recall")
plt.ylabel("Precision")
plt.yticks([.1,.3,.6, 1])

plt.show()



