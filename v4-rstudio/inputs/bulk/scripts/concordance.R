library(survival)
d<-read.csv("analysis-data/TCGA_OS.csv");names(d)[1:4]<-c("os_time","os_status","age_at_index","figo_clean")
bootstrap_optimism_corrected <- function(formula, data, B=200, seed=12345) {
    set.seed(seed)

    # Extract variable names from formula
    vars <- all.vars(formula)
    # The first two are the time and status for the Surv response
    time_var <- vars[1]
    status_var <- vars[2]
    # The rest are the predictors
    predictor_vars <- vars[-(1:2)]

    # Prepare data for the formula: we need the response variables and the predictors
    formula_data <- data[, c(time_var, status_var, predictor_vars), drop=FALSE]

    # Fit apparent model on full data
    apparent_fit <- coxph(formula, data=formula_data)
    apparent_cindex <- concordance(apparent_fit)$concordance

    # Bootstrap optimism correction
    optimism_values <- numeric(B)
    successful_fits <- 0

    for (b in 1:B) {
        # Resample indices
        boot_indices <- sample(1:nrow(data), replace=TRUE)
        boot_data <- formula_data[boot_indices, , drop=FALSE]
        orig_data <- formula_data  # original data for testing

        # Fit bootstrap model
        boot_fit <- tryCatch({
            coxph(formula, data=boot_data)
        }, error = function(e) NULL)

        if (!is.null(boot_fit)) {
            # C-index of bootstrap model on bootstrap sample (training C-index)
            train_cindex <- concordance(boot_fit)$concordance
            # C-index of bootstrap model on original dataset
            test_cindex <- concordance(boot_fit, newdata=orig_data)$concordance
            # Optimism for this replicate
            optimism_values[b] <- train_cindex - test_cindex
            successful_fits <- successful_fits + 1
        } else {
            optimism_values[b] <- NA
        }
    }

    # Calculate mean optimism from successful replicates
    mean_optimism <- mean(optimism_values, na.rm=TRUE)
    # Corrected C-index = apparent C-index - mean optimism
    corrected_cindex <- apparent_cindex - mean_optimism

    list(
        apparent = apparent_cindex,
        optimism = mean_optimism,
        corrected = corrected_cindex,
        successful_fits = successful_fits,
        failed_fits = B - successful_fits,
        optimism_values = optimism_values
    )
}


out<-lapply(c("Base",names(d)[-(1:4)]),function(gene){
 f<-reformulate(c("age_at_index","factor(figo_clean)",if(gene!="Base")gene),"Surv(os_time,os_status)")
 a<-bootstrap_optimism_corrected(f,d)
 data.frame(Gene=gene,Apparent_Cindex=a$apparent,Optimism=a$optimism,Corrected_Cindex=a$corrected,Successful_Bootstrap=a$successful_fits,Failed_Bootstrap=a$failed_fits)
})
out<-do.call(rbind,out);out$Delta_Cindex_vs_Base<-out$Corrected_Cindex-out$Corrected_Cindex[1]
dir.create("reproduced",showWarnings=FALSE);write.csv(out,"reproduced/concordance.csv",row.names=FALSE)
