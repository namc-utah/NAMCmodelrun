AIM26=NAMCr::query('samples',
                   projectId=6767)
AIM26=AIM26[AIM26$usState!='Alaska',]

SCs=read.csv('C://Users//andrew.caudillo.BUGLAB-I9//Box//NAMC//Research Projects//AIM//Sample submission//submission_2026//AIM26_SC_samples.csv')

SC_comp=dplyr::left_join(AIM26,SCs[,1:3],by='visitId')

#can also do a right join, which will remove the sites that don't match.

SC_clean=SC_comp[!is.na(SC_comp$SC),]

#use this for any water quality model.
if(modelID %in% c(301:303)){
  names(finalResults)[2]='E'
  finalResults$modelId=modelID
  finalResults$fixedCount=0
}
