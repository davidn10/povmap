HTapprox <- function(y,weights,smp_data,smp_domains,method) {
  smp_data <- data.frame(indicator = smp_data[,y],weights=smp_data[,weights],Domain=smp_data[,smp_domains])
  smp_data$pik <- 1/smp_data$weights
var <- as.vector(by(data = smp_data[c("indicator","pik")],
                      INDICES = smp_data$Domain,
                      FUN = approx_var_est,
                      y=smp_data$indicator, 
                      pik=smp_data$pik,
                      method=method
                      ))
  sumbydomain <- by(data=smp_data$weights,INDICES=smp_data$Domain,FUN=sum)

                      
  

   
  var <- var/(sumbydomain^2)

  
  return(var)  
}
library(povmap)
library(UPSvarApprox)
library(mase)
data("eusilcA_smp")
smp_data <- "EUsilcA_smp"
#debug(HTapprox)
#eusilcA_smp$ones <-rep(10,1945)
eusilcA_smp <- eusilcA_smp[order(eusilcA_smp$district),]
var <- HTapprox(y="eqIncome",weights="weight",smp_domains="district",smp_data=eusilcA_smp,method="Hajek")

eusilcA_smp$weightinv <- 1/eusilcA_smp$weight 
eusilcA_smp$ones <- 1 

var2 <- horvitzThompson(y=eusilcA_smp$eqIncome[eusilcA_smp$district=="Amstetten"],pi=eusilcA_smp$weightinv[eusilcA_smp$district=="Amstetten"],
                        var_est=T,var_method="LinHTSRS")


sumw=sum(eusilcA_smp$weight)
summary(var)
head(var)
direct <- povmap:::direct(y="eqIncome",weights="weight",smp_domains="district",smp_data=eusilcA_smp,var=TRUE,HT=TRUE)
summary(direct$MSE$Mean)
head(direct$MSE$Mean)

sumw <- as.data.frame(by(data=eusilcA_smp$weight,INDICES=eusilcA_smp$district,FUN=sum))
sumw[,"district"]<-rownames(sumw)

head(direct$MSE$Mean)
var2$pop_mean_var
head(var)
direct_all <- povmap:::direct(y="eqIncome",weights="weight",smp_domains="ones",HTmethod="Simple",smp_data=eusilcA_smp,var=TRUE,HT=TRUE)
direct_all2 <- povmap:::direct(y="eqIncome",weights="weight",smp_domains="ones",HTmethod="Hajek",smp_data=eusilcA_smp,var=TRUE,HT=TRUE)
direct_all3 <- povmap:::direct(y="eqIncome",weights="weight",smp_domains="ones",HTmethod="FixedPoint",smp_data=eusilcA_smp,var=TRUE,HT=TRUE)

#HTapprox_all <- HTapprox(y="eqIncome",weights="weight",smp_domains="ones",smp_data=eusilcA_smp,method="FixedPoint")
mase_all <- horvitzThompson(y=eusilcA_smp$eqIncome,pi=eusilcA_smp$weightinv,
                            var_est=T,var_method="bootstrapSRS")

eusilcA_smp$pik <- 1/eusilcA_smp$weight
eusilcA_smp$pik <- eusilcA_smp$pik*as.integer(sum(eusilcA_smp$pik))/sum(eusilcA_smp$pik)

sum(eusilcA_smp$pik)
pik <- 1/eusilcA_smp$weight
#pikl <- jip_approx(eusilcA_smp$pik, method="Brewer4")

eusilcA_smp$poor <- as.numeric(eusilcA_smp$eqIncome < 10885.329)

#Htapprox_all_poor <- HTapprox(y="poor",weights="weight",smp_domains="ones",smp_data=eusilcA_smp,method="Hajek")

#A <- HTvar(y=eusilcA_smp$eqIncome, pikl=pikl, sample=T, method="HT")
#A <- A / (sum(eusilcA_smp$weight)^2)
#summary(A)
# Mean direct function 
direct_all$MSE$Mean
# [1] 297537.9
# Stata version 
# 297549.6 
# Mean Hajek  
# [1] 106,714.7
#Mean Deville2 
# [1] 106,714.7
#Deville3 106,736.9
#Brewer1 
#[1] 106,736.9
#Rosen 
#106,720.3
#FIxedPoint 
#[1] 106716.9
#MASE Options 
#LinHTSRS
#[1] 52550.72
#LinHB
#[1] 106714.7
#LinHH
#[1,] 113414.2
#LinHT requires second order inclusion probs 
#BootstrapSRS 
#[1,] 94402.91


#data("incomedata")
#sae <- sae:::direct(y=eusilcA_smp$eqIncome,sweight=eusilcA_smp$weight,dom=eusilcA_smp$district,domsize=sumw,replace=TRUE)
#sae$var=sae$SD^2
#summary(sae$var)




