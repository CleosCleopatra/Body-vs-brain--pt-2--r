setwd("C:/Users/elsae/OneDrive - Chalmers/Chalmers/Stochastic/R")
sleeptab <- read.table('sleeptab.dat', header=TRUE)
attach(sleeptab) #attach the data

logbrwt <- log(brwt) #Create variable for the log value of brain weight
logbwt <- log(bwt) #Create variable for log value of body weight

plot(logbwt, logbrwt, main="Log body vs. brain weight", xlab="Log body", ylab="log brain") #Scatterplot of log values, to see about what they look like.
LogModel <- lm(logbrwt~logbwt) #Model for log values created

#Calculation of s
s <- sqrt(sum(residuals(LogModel)^2)/(length(logbrwt)-2))

upper_bounds <- numeric(16) #Initalizes a vector for the values for the upper bound
lower_bounds <- numeric(16) #Initalizes a vector for the values for the lower bound

set.seed(321) #Ensures results are the same  

for (y in -5:10){ #Goes through every value in the interval
  norm_values <- rnorm(2000, mean=0, sd=s) #Generates the random numbers
  observations <- LogModel$coefficients[1]+LogModel$coefficients[2]*(y)+norm_values #Calculates a value for observations
  
  upper_bounds[y+6]<- quantile(observations, probs=0.975) #Calculate the upper bound for the brain weight
  lower_bounds[y+6] <- quantile(observations, probs=0.025) #Calculates the lower bound for the brain weight
}


plot(logbwt,logbrwt, main="Log body weight vs. log brain weight", xlab="Log body weight (kg)", ylab="log brain weight (g)") #Creates a scatter plot for the log values for the brain and body weight

lines(-5:10, y=upper_bounds, col="red") #Adds a line for the upperbound to the plot
lines(-5:10, y=lower_bounds, col="blue") #Adds a line for the lowerbound to the plot

approx_upper <- approx(x=-5:10, y=upper_bounds, xout=logbwt)$y #Approximates the values on the upperbound
approx_lower <- approx(x=-5:10, y=lower_bounds, xout=logbwt)$y #Approximates the values on the lowerbound

outside_upper <- which(logbrwt>approx_upper) #Checks which values are outside the upper bound
outside_lower <- which(logbrwt<approx_lower) #Checks which values are outside the inner bound

print("Outside upper")
print(outside_upper)
print("Outside lower")
print(outside_lower)
distance_outside_up <- logbrwt[outside_upper]-approx_upper[outside_upper]
distance_outside_lo <- logbrwt[outside_lower]-approx_lower[outside_lower]
print("Amount outside:")
print(distance_outside_up)
print(distance_outside_lo)

#They are not outside the bounds by a considerable amount. 


#ii)

model <- lm(brwt~bwt) #Creates a model
set.seed(321) #Ensures results are the same

#To calculate s for this model
s_nl <- sqrt(sum(residuals(model)^2)/(length(brwt)-2))


upper_bounds_nl <- numeric(701) #Initalizes a vector for the values for the upper bound
lower_bounds_nl <- numeric(701) #Initalises a vector for the values for the lower bound
for (y in seq(0,7000, 10)){ #Repeates the code for every tenth value in the interval
  observations_nl <- numeric(2000) #Initalizes a vector for the observations
  norm_values_nl <- rnorm(2000, mean=0, sd=s_nl) #Generates random values
  for (x in 1:2000){ #Ensures that 2000 different observations are calculated
    observations_nl[x] <- model$coefficients[1]+model$coefficients[2]*(y)+norm_values_nl[x] #Calculates observations
  }
  upper_bounds_nl[(y/10)+1]<- quantile(observations_nl, probs=0.975) #Finds values for the upper bound
  lower_bounds_nl[(y/10)+1] <- quantile(observations_nl, probs=0.025) #Finds values for the lower bound
}

plot(bwt,brwt, main="Brain weight vs. body weight with prediction intervals", xlab="Bodyweight (kg)", ylab="Brainweight (g)") #Creates a scatterplot for the values

lines(seq(0,7000,10), y=upper_bounds_nl, col="red") #Draws a red line with the upper bounds
lines(seq(0,7000,10), y=lower_bounds_nl, col="blue") #Blue line for lower bound

approx_upper_nl <- approx(x=seq(0,7000,10), y=upper_bounds_nl, xout=bwt)$y #approximates values for the upper bounds
approx_lower_nl <- approx(x=seq(0,7000,10), y=lower_bounds_nl, xout=bwt)$y #Approximates values for the lower bounds

outside_upper_n <- which(brwt>approx_upper_nl) #What values are outside of the upper bound
outside_lower_n <- which(brwt<approx_lower_nl) #What values are outside the inner bound

print(outside_upper_n)
print(outside_lower_n)
brwt[outside_upper_n]-approx_upper_nl[outside_upper_n]
brwt[outside_lower_n]-approx_lower_nl[outside_lower_n]


#Exercise 2
#Remove the outliers
new_data <- sleeptab[-c(34,50,61), ]



N <- nrow(new_data)
n <- floor(0.8*N)

#Ensure reproducibility
set.seed(321)

#Define testing and training datasets
indices <- sample.int(N, n)
training <- new_data[indices,]
testing <- new_data[-indices,]

#Initialize a vector to store the values of pMSE
pMSE <- numeric(5)

#Creates model with polynomial degrees between 1 and 5
for (p in 1:5){
  #create model with p degrees
  pMSEmodel <- lm(brwt~poly(bwt,p,raw=TRUE), data=training) 
  #Make predictions based on model
  predictions <- predict(pMSEmodel, newdata=testing)
  
  #Calculate pMSE
  residuals <- testing$brwt-predictions
  pMSE[p] <- (1/(N-n))*sum(residuals^2)
}


#Calculate sqrt of pMSE
pMSE_sqrt<-sqrt(pMSE)
#Plot pMSE sqrt against p
plot(1:5, pMSE_sqrt, xlab='p', ylab='sqrt of pMSE', main='sqrt of pMSE vs. p') 
lines(1:5, pMSE_sqrt, col="blue")
plot(1:4, pMSE_sqrt[-5], xlab='p (1-4)', ylab='sqrt of pMSE', main='sqrt of pMSE vs. p, without p=5')
lines(1:4, pMSE_sqrt[-5], col="blue")

#ii)
best_p <- which.min(pMSE_sqrt)
print(best_p)
#I would say that p=1 gives the best model, since it has about the same sqrt(pMSE) as p=2, but is a simpler model

#iii)

#Initalize a matrix to store the values for sqrt(pMSE)
pMSE_sq<- matrix(nrow=500, ncol=5)

#Ensure reproducibility
set.seed(321)

#500 iterations of the training/testing data selction and testing of different models
for (i in 1:500){
  #Divides data into testing and training set
  indices <- sample.int(N, n)
  training <- new_data[indices,]
  testing <- new_data[-indices,]
  
  #Create models with different polynomial degrees
  for (p in 1:5){
    #Create a model and make predictions from it
    model <- lm(brwt~poly(bwt,p,raw=TRUE), data=training)
    predictions <- predict(model, newdata=testing)
    
    #Calculation of pMSE
    residuals <- testing$brwt-predictions
    pMSE_sq[i, p] <- sqrt((1/(N-n))*sum(residuals^2))  
  }
}
pMSE_sq
#Calculate median of sqrt(pMSE)
pMSE_sq_median<-apply(pMSE_sq, 2, median)

#Plotting
plot(1:5, pMSE_sq_median, xlab="p", ylab="sqrt(pMSE)", main="p vs. sqrt(pMSE)")
plot(1:5, pMSE_sq_median, ylim=(c(0,15000)), xlab="p", ylab="sqrt(pMSE)", main="p vs. pMSE, expanded y-axis")

lines(seq(1,5), apply(pMSE_sq, 2, quantile, 0.9))
lines(seq(1,5), apply(pMSE_sq, 2, quantile, 0.1))

plot(1:5, pMSE_sq_median, ylim=(c(0,170)), xlab="p", ylab="sqrt(pMSE)", main="p vs. pMSE, expanded y-axis")
lines(seq(1,5), apply(pMSE_sq, 2, quantile, 0.1))

#Finding smallest, second smallest, etc. sqrt(pMSE)
order(pMSE_sq_median)



#Initalize a matrix to store the values for sqrt(pMSE)
pMSE_sq<- matrix(0, nrow=500, ncol=5)

#Ensure reproducibility
set.seed(321)

#500 iterations of the training/testing data selction and testing of different models
for (i in 1:500){
  #Divides data into testing and training set
  indices <- sample.int(N, n)
  training <- new_data[indices,]
  testing <- new_data[-indices,]
  pMSE_res <- numeric(5)
  #Create models with different polynomial degrees
  for (p in 1:5){
    #Create a model and make predictions from it
    model <- lm(brwt~poly(bwt,p,raw=TRUE), data=training)
    predictions <- predict(model, newdata=testing)
    
    #Calculation of pMSE
    residuals <- testing$brwt-predictions
    pMSE_res[p] <- sqrt((1/(N-n))*sum(residuals^2))  
  }
  pMSE_sq[i,]<- pMSE_res
}
pMSE_sq
#Calculate median of sqrt(pMSE)
pMSE_sq_median<-apply(pMSE_sq, 2, median)

#Plotting
plot(1:5, pMSE_sq_median, xlab="p", ylab="sqrt(pMSE)", main="p vs. sqrt(pMSE)")
plot(1:5, pMSE_sq_median, ylim=(c(0,15000)), xlab="p", ylab="sqrt(pMSE)", main="p vs. pMSE, expanded y-axis")

lines(seq(1,5), apply(pMSE_sq, 2, quantile, 0.9))
lines(seq(1,5), apply(pMSE_sq, 2, quantile, 0.1))

plot(1:5, pMSE_sq_median, ylim=(c(0,170)), xlab="p", ylab="sqrt(pMSE)", main="p vs. pMSE, expanded y-axis")
lines(seq(1,5), apply(pMSE_sq, 2, quantile, 0.1))

#Finding smallest, second smallest, etc. sqrt(pMSE)
order(pMSE_sq_median)


#iv)
setwd("C:/Users/elsae/OneDrive - Chalmers/Chalmers/Stochastic/R")
sleeptab <- read.table('sleeptab.dat', header=TRUE)
attach(sleeptab) #attach the data
library(MASS) #Load MASS package

#a)
#Create a new model
model <- lm(brwt~bwt) 
#Plot loglikelihood vs. lambda
bc<- boxcox(model) 
#Plotting (bwt against log(brwt))
plot(bwt, log(brwt), xlab="bwt", ylab="Transformed brwt", main="Transformed brwt vs. bwt")

#b)
#Create a new model
model_log <- lm(brwt~log(bwt))
#Plot log-likelihood vs. lambda
bc_log<-boxcox(model_log)

#Plotting (log bwt against log(brwt))
plot(log(bwt), log(brwt), xlab="log(bwt)", ylab="Transformed brwt", main="Transformed brwt vs. log(bwt)")

#c)  
#removing the NA entries from brwt and lifespan
sleeptab_wl<- sleeptab[complete.cases(sleeptab$lifespan, sleeptab$brwt), ] #remove entries with NA for lifespan

#Model 1
#Generate model
model_test1 <- lm(brwt~lifespan, data=sleeptab_wl)

#Apply box-cox transformation and plot log-likelihood against lambda
bc_1<-boxcox(model_test1)
#Finding optimal lambda
id_max_1 <- which(bc_1$y==max(bc_1$y))
lambda_1 <- bc_1$x[id_max_1]

#Model 2

#Generate model
model_test2<- lm(brwt~log(lifespan), data=sleeptab_wl)

#plot log-likelihood against lambda
bc_2<-boxcox(model_test2)
#Since the 95% confidence interval in the plot includes zero, I use log()

#Plot the two models
par(mfrow=c(1,2))
#Plot model 1
plot(sleeptab_wl$lifespan, ((sleeptab_wl$brwt^lambda_1-1)/lambda_1), xlab="lifespan", ylab="Transformed brwt", main="Model 1")
#Plot model 2
plot(log(sleeptab_wl$lifespan), log(sleeptab_wl$brwt), xlab="Log(lifespan)", ylab="Transformed brwt", main="Model 2")
par(mfrow=c(1,1))

#Model 2 looks more linear
