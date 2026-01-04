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
    
    for ii in range(len(probFrameExt)):

        probSum = max(probFrameExt[ii,1:5])
        probMax = max(probFrameExt[ii,1:5])
        if not np.isnan(probSum):
            # if (sum(list(probFrameExt.iloc[ii,1:5])) >= thr):
            if probMax >= thr:
                # true decision
                # discard if NaN
                if not np.isnan(probFrameExt[ii,5]):
                    if (probFrameExt[ii,5]==1) :
                        # true positive
                        tp +=1
                    else:
                        # false positive
                        fp +=1

            else:
                # false decision
                # discard if NaN
                if not np.isnan(probFrameExt[ii,5]):
                    if (probFrameExt[ii,5]==1) :
                        # false negative
                        fn +=1
                    else:
                        # true negative
                        tn +=1
    
    precision = tp/(tp+fp)
    recall = tp/(tp+fn)
    fpr =fp/(fp+tn)
    
    if debug:
        F1=(2*precision*recall)/(precision+recall)
        MCC=(tp*tn-fp*fn)/math.sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn))
        print(f"tp : {tp}, tn : {tn}, fp : {fp}, fn : {fn}, precision : {precision}, recall : {recall}, F1 :{F1}, MCC: {MCC}")



     

    return precision, recall, fpr 
 
##########################################################################


dataProcessFlag = 0
savingFlag = 1

if dataProcessFlag:

    output1Frame = pd.read_excel ("...your_working_directory/output1.xlsx", sheet_name='output2')
    snvListFrame = pd.read_excel ("...your_working_directory/precision_recall/snv_list.xlsx", sheet_name='snv_list')

    output1Frame = output1Frame.drop(output1Frame.index[0:29])

    probFrame       = output1Frame.iloc[:, [2] + list(range(9,13))]
    realResultFrame = snvListFrame.iloc[:, [16, 24]]


    resultVec = [0] * probFrame.shape[0]

    for ii in range(len(probFrame)):
        dd = realResultFrame[realResultFrame.iloc[:,0]==probFrame.iloc[ii,0]]
        resultVec[ii] = dd.iloc[0,1]
        
    probFrameExt =  probFrame.assign(NewCol = resultVec)
    
    # save csv file
    probFrameExt.to_csv('...your_working_directory/probFrame.csv')

else:
   
    csvFilePath  = '...your_working_directory/probFrame.csv'
    probFrameExt = pd.read_csv(csvFilePath) 
    probFrameExt = probFrameExt.drop(probFrameExt.columns[0], axis=1)


probFrameExt_np = pd.DataFrame(probFrameExt).to_numpy()

thrVec = np.linspace(0, .99, 100)
# thrVec = [0.02, 0.03]
precisionVec = [0] * len(thrVec)
recallVec = [0] * len(thrVec)
fprVec = [0] * len(thrVec)

for ii in range(len(thrVec)):
    precisionVec[ii], recallVec[ii], fprVec[ii]= calculatePrecisionRecall(probFrameExt_np, thrVec[ii])

auc=metrics.auc(fprVec, recallVec)
print (f"auc:{auc}")
# Saving the objects:

distVec = np.array(len(precisionVec))

precisionVec_nd = np.array(precisionVec)
recallVec_nd = np.array(recallVec)

distVec = (recallVec_nd-precisionVec_nd)**2

minThrInx = np.argmin(distVec)

minThr = thrVec[minThrInx]
print(f"optimal thr = {minThr}")

calculatePrecisionRecall(probFrameExt_np, minThr, 1)

if savingFlag:
    f = open('spai_p_data.pkl', 'wb')
    pickle.dump(precisionVec, f)
    f.close()

    f = open('spai_r_data.pkl', 'wb')
    pickle.dump(recallVec, f)
    f.close()
    

plt.figure(1)
plt.plot(recallVec, precisionVec)
plt.xlabel("Recall")
plt.ylabel("Precision")
plt.xlim([0,1])
plt.ylim([0,1])

plt.figure(2)
plt.semilogy(recallVec, precisionVec)
plt.xlabel("Recall")
plt.ylabel("Precision")
plt.yticks([.1,.3,.6, 1])




