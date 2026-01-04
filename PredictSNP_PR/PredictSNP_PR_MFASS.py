import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


############################# function #####################################

def calculatePrecisionRecall (probFrameExt, thr):
    tp = 0
    fn = 0
    fp = 0
    tn = 0
    cc = 0

    for ii in range(len(probFrameExt)):

        probVal = probFrameExt[ii,1]

        if not pd.isnull(probVal):
            # if (sum(list(probFrameExt.iloc[ii,1:5])) >= thr):
            if probVal >= thr:
                # true decision
                # discard if NaN
                cc += 1
                if not np.isnan(probFrameExt[ii,2]):
                    if (probFrameExt[ii,2]==1) :
                        # true positive
                        tp +=1
                    else:
                        # false positive
                        fp +=1

            else:
                # false decision
                # discard if NaN
                if not np.isnan(probFrameExt[ii,2]):
                    if (probFrameExt[ii,2]==1) :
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
    

    return precision, recall            

##########################################################################


dataProcessFlag = 0


if dataProcessFlag:

    output1Frame = pd.read_excel ("...your_working_directory/outputVCF37.xlsx", sheet_name='GWAVA')
    snvListFrame = pd.read_excel ("...your_working_directory/snv_list.xlsx", sheet_name='snv_list')

# windows
    # output1Frame = pd.read_excel ("...your_working_directory\outputVCF37.xlsx", sheet_name='FUNSEQ')
    # snvListFrame = pd.read_excel ("...your_working_directory\snv_list.xlsx", sheet_name='snv_list')


    # output1Frame = output1Frame.drop(output1Frame.index[0:29])

    probFrame       = output1Frame.iloc[:, [1,3]]
    realResultFrame = snvListFrame.iloc[:, [16, 24]]


    resultVec = [0] * probFrame.shape[0]

    for ii in range(len(probFrame)):
        dd = realResultFrame[realResultFrame.iloc[:,0]==probFrame.iloc[ii,0]]
        resultVec[ii] = dd.iloc[0,1]
        
    probFrameExt =  probFrame.assign(NewCol = resultVec)
    
    # save csv file
    probFrameExt.to_csv('/...your_working_directory/probFrame_GWAVA.csv')

else:
    csvFilePath  = '...your_working_directory/probFrame_FUNSEQ.csv'
    # csvFilePath  = '...your_working_directory/probFrame_FUNSEQ.csv'
    probFrameExt = pd.read_csv(csvFilePath) 
    probFrameExt = probFrameExt.drop(probFrameExt.columns[0], axis=1)


probFrameExt_np = pd.DataFrame(probFrameExt).to_numpy()

thrVec = np.linspace(0, .98, 100)
# thrVec = [0.5, 0.7]
precisionVec = [0] * len(thrVec)
recallVec = [0] * len(thrVec)

for ii in range(len(thrVec)):
    precisionVec[ii], recallVec[ii] = calculatePrecisionRecall(probFrameExt_np, thrVec[ii])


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



