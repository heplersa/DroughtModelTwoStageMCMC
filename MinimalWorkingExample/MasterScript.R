##########################################################
##########################################################
##### Master Script to Replicate Results of the ##########
##### Minimal Working Example in the Supplement ##########
##########################################################
##########################################################

set.seed(1229)

source('StageOneDrought.R')

source('StageTwoDrought.R')


#### side-by-side boxplots of coefficients
coeff.nms <- c("Intercept","Evapotranspiration","Soil Moisture","Soil Temperature")
png('BetaBoxplots.png',width=6,height=6,units="in",res=300)
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1),mgp=c(2,.7,0))
for (j in 1:4) {
  boxplot(
    t(beta.out[, j, ]),
    main = coeff.nms[j],
    xlab = "Locations",
    ylab = "Posterior Samples",
    names = 1:10,
    cex.lab = 1.5, cex.axis = 1.3,
    col = "gray"
  )
}
dev.off()

### boxplots of rho and sigma.sq
png('MoreBoxplots.png',width=6,height=3,units="in",res=300)
par(mfrow = c(1, 2), mar = c(4, 4.5, 2.5, 1),mgp=c(2,.7,0))
boxplot(
  t(rho.Z.out),
  main = "Rho",
  xlab = "Locations",
  ylab = "Posterior Samples",
  names = 1:10,
  cex.lab = 1.25, cex.axis = 1.2,
  col = "gray"
)
boxplot(
  t(sigma.sq.out),
  main = "Variance",
  xlab = "Locations",
  ylab = "Posterior Samples",
  names = 1:10,
  cex.lab = 1.25, cex.axis = 1.2,
  col = "gray"
)
dev.off()

