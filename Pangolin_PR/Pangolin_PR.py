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
        resultVal = probFrameExt[ii,0]

        if not probVal==-1:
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
    precision = np.float64(tp)/(tp+fp)
    recall = np.float64(tp)/(tp+fn)
    
    # precision = tp/(tp+fp)
    # recall = tp/(tp+fn)
    fpr =fp/(fp+tn)
    if debug:
        F1=(2*precision*recall)/(precision+recall)
        MCC=(tp*tn-fp*fn)/math.sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn))
        print(f"tp : {tp}, tn : {tn}, fp : {fp}, fn : {fn}, precision : {precision}, recall : {recall}, F1 :{F1}, MCC: {MCC}")


    return precision, recall, fpr            


         

##########################################################################


dataProcessFlag = 0


if dataProcessFlag:

    outputFrame = pd.read_excel ("...your_working_directory/MFASS_pangolin_csv_v38.xlsx", sheet_name='MFASS_pangolin')
    snvListFrame = pd.read_excel ("...your_working_directory/snv_list.xlsx", sheet_name='snv_list')

# windows
    # outputFrame = pd.read_excel ("...your_working_directory\outputVCF37.xlsx", sheet_name='FUNSEQ')
    # snvListFrame = pd.read_excel ("...your_working_directory\snv_list.xlsx", sheet_name='snv_list')


    # outputFrame = outputFrame.drop(outputFrame.index[0:29])

    probFrame       = outputFrame.iloc[:, [2, 5, 10,8]]
    realResultFrame = snvListFrame.iloc[:, [19, 4, 25]]


    probVec = [-1] * realResultFrame.shape[0]

    for ii in range(len(realResultFrame)):
        if not pd.isna(realResultFrame.iloc[ii,0]):   # if location is not nan
            # logicArray = np.all([ realResultFrame.iloc[:,0]==probFrame.iloc[ii,0], realResultFrame.iloc[:,1]==probFrame.iloc[ii,1] ], axis=0)
            logicArray_pos = probFrame.iloc[:,0]==realResultFrame.iloc[ii,0]
            posMatched = probFrame[logicArray_pos]
            allMatched = posMatched[posMatched.iloc[:,1]==realResultFrame.iloc[ii,1]]
            # allMatched = realResultFrame[logicArray]
            if len(allMatched)>0: # if matched
                if allMatched.iloc[0,2] > allMatched.iloc[0,3]:
                    probVec[ii] = allMatched.iloc[0,2]
                else:
                    probVec[ii] = allMatched.iloc[0,3]
            else:   # if not matched
                probVec[ii] = -1   
        else: # assign -1 if location is nan
            probVec[ii] = -1

        if ii % 50000 == 0:
            print(ii/len(probFrame)*100)        

    resultFrameExt =  realResultFrame.assign(NewCol = probVec)
    
    # # save csv file
    resultFrameExt.to_csv('...your_working_directory/resultFrame_pangolin.csv')

else:
    csvFilePath  = '...your_working_directory/resultFrame_pangolin.csv'
    # csvFilePath  = '/home/ufuk/ws/python/ws/elif_python/phd/precision_recall/spip/probFrame_FUNSEQ.csv'
    # probFrameExt = pd.read_csv(csvFilePath) 
    resultFrameExt = pd.read_csv(csvFilePath) 
    resultFrameExt = resultFrameExt.drop(resultFrameExt.columns[0], axis=1)


# probFrameExt_np = pd.DataFrame(probFrameExt).to_numpy()
resultFrameExt_np = pd.DataFrame(resultFrameExt.iloc[:,2:4]).to_numpy()

thrVec = np.linspace(0, .88, 100)
# thrVec = [0.5, 0.7]
precisionVec = [0] * len(thrVec)
recallVec = [0] * len(thrVec)
fprVec = [0] * len(thrVec)

# 

for ii in range(len(thrVec)):
    precisionVec[ii], recallVec[ii], fprVec[ii] = calculatePrecisionRecall(resultFrameExt_np, thrVec[ii])
    if ii % 10 == 0:
        print(ii/len(thrVec)*100)

# Saving the objects:

f = open('pang_p_mfass_all.pkl', 'wb')
pickle.dump(precisionVec, f)
f.close()

f = open('pang_r_mfass_all.pkl', 'wb')
pickle.dump(recallVec, f)
f.close()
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

calculatePrecisionRecall(resultFrameExt_np, minThr, 1)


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



