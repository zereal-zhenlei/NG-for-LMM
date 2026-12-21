#################
## Auxilary functions
##################

# prepare_only = TRUE 返回供同一次拟合的多个权重向量共用的目标函数。
fn <- function(w, prepare_only = FALSE) {
    X <- as.matrix(Xrbind)
    Z <- as.matrix(Zbdiag)
    p <- ncol(X)

    # 使用相对协方差尺度：
    # K = (Sigma / sigma2)^(-1)
    # H = (X' K X)^(-1)
    K <- sigma2 * as.matrix(inv_Sigma)
    H <- as.matrix(inv_XSigmaX) / sigma2
    Q <- K %*% X

    V1 <- Q %*% H %*% t(Q)
    A1 <- K - V1
    e1 <- drop(A1 %*% y)
    yAy <- sum(y * e1)
    if (!is.finite(yAy) || yAy <= 0)
        stop("全模型的 y' A_NG(1) y 必须为正。")

    # 将单个个体的协方差导数扩展到全部 n 个个体。
    lift <- function(E) Z %*% (diag(n) %x% E) %*% t(Z)

    # 每个个体的相对协方差 C = Dhat / sigma2 = L L'。
    # 带主元的 Cholesky 分解也能处理拟合在低秩边界上的情形。
    C <- as.matrix(Dhat) / sigma2
    k <- nrow(C)
    R <- suppressWarnings(chol(C, pivot = TRUE))
    pivot <- attr(R, "pivot")
    r <- attr(R, "rank")

    if (r > 0L) {
        L <- t(R)[order(pivot), seq_len(r), drop = FALSE]
        ij <- which(lower.tri(matrix(0, k, r), diag = TRUE),
                    arr.ind = TRUE)
        S <- nrow(ij)

        # E[[s]] = dL/dtheta_s
        # M[[s]] = d(Sigma / sigma2)/dtheta_s
        E <- M <- KM <- vector("list", S)
        for (s in seq_len(S)) {
            E[[s]] <- matrix(0, k, r)
            E[[s]][pivot[ij[s, 1]], ij[s, 2]] <- 1

            T <- tcrossprod(E[[s]], L)
            M[[s]] <- lift(T + t(T))
            KM[[s]] <- K %*% M[[s]]
        }

        # Me 的第 s 列为 M_s A1 y；v_s = y' A1 M_s A1 y。
        Me <- do.call(cbind, lapply(M, function(m) drop(m %*% e1)))
        v <- drop(crossprod(Me, e1))

        # 公式 (9)：全模型剖面似然的 Hessian。
        B <- 2 * N / yAy * crossprod(Me, A1 %*% Me) -
             N / yAy^2 * tcrossprod(v)

        for (i in seq_len(S)) {
            for (j in seq_len(i)) {
                bij <- B[i, j] - sum(KM[[i]] * t(KM[[j]]))

                # 文章以协方差元素为参数；此处以 L 的元素为参数。
                # 因 C = L L'，同列参数还要计入二阶导数。
                if (ij[i, 2] == ij[j, 2]) {
                    T <- tcrossprod(E[[i]], E[[j]])
                    Mij <- lift(T + t(T))
                    bij <- bij + sum(K * Mij) -
                           N / yAy * sum(e1 * (Mij %*% e1))
                }
                B[i, j] <- B[j, i] <- bij
            }
        }

        # 公式 (10)、(8)：G 的第 s 行为 d theta_hat_s / d y'。
        tildeB <- 2 * N / yAy * (t(A1 %*% Me) - outer(v, e1) / yAy)
        G <- solve(B, tildeB)
    }

    evaluate <- function(w) {
        stopifnot(length(w) == p)
        Vw <- sweep(Q, 2L, as.numeric(w), "*") %*% H %*% t(Q)
        Aw <- K - Vw
        ew <- drop(Aw %*% y)
        rho <- N - sum(diag(Aw))
        if (r > 0L) {
            for (s in seq_len(S)) {
                dmu <- K %*% (M[[s]] %*% ew) - Vw %*% Me[, s]
                rho <- rho + sum(G[s, ] * dmu)
            }
        }
        sum(ew^2) + 2 * sigma2 * rho
    }

    if (prepare_only) return(evaluate)
    evaluate(w)
}

compare <- function(dataFrame, zero_tol = 0, mu_true = NULL, mu_hat = NULL) {
    beta0 <- dataFrame[[1L]]
    beta_est <- dataFrame[[2L]]

    active <- beta0 != 0
    selected <- abs(beta_est) > zero_tol
    sq_error <- (beta_est - beta0)^2

    metrics <- c(
        rmse_all      = sqrt(mean(sq_error)),
        rmse_zero     = sqrt(mean(sq_error[!active])),
        rmse_non_zero = sqrt(mean(sq_error[active])),
        false_pos     = sum(selected & !active), # 误选
        false_neg     = sum(!selected & active), # 漏选
        exact_support = as.numeric(all(selected == active))
    )
    if (is.null(mu_true) && is.null(mu_hat)) return(metrics)
    if (!is.numeric(mu_true) || !is.numeric(mu_hat) ||
        length(mu_true) == 0L || length(mu_true) != length(mu_hat)) {
        stop("mu_true 和 mu_hat 必须是按相同观测顺序排列的等长数值向量。")
    }
    c(metrics, mse_mu = mean((as.numeric(mu_hat) - as.numeric(mu_true))^2))
}

# compare <- function(dataFrame) {
#     beta0 <- dataFrame[, 1]
#     betahat <- dataFrame[, 2]
#     p <- length(beta0)
#     Zero_Index <- which(beta0 == 0)
#     None_Zero_Index <- setdiff(1:p, Zero_Index)
    
#     bias <- beta0 - betahat
#     rmse_all <- rmse(beta0, betahat)
#     rmse_zero <- rmse(beta0[Zero_Index], betahat[Zero_Index])
#     rmse_non_zero <- rmse(beta0[None_Zero_Index], betahat[None_Zero_Index])
#     error_num <- length(Zero_Index) - sum(betahat[Zero_Index] == 0) # 
#     return(c(rmse_all, rmse_zero, rmse_non_zero, error_num))   
# }
#     return(list(rmse_all = rmse_all, rmse_zero = rmse_zero,
#                 rmse_non_zero = rmse_non_zero, error_num = error_num))

# Exam 2 的 Gaussian RPQL 更新在单个网格随机截距下的分组形式。
# lambda[2] 固定为 0；旧算法的随机效应数值截断仍保留。
fit_grid_rpql <- function(problem, start, method, lambda, enet_alpha) {
    stopifnot(length(lambda) == 2L, is.finite(lambda[1L]), lambda[1L] >= 0,
              lambda[2L] == 0)
    lam <- lambda[1L]
    beta <- start$beta
    b <- start$b
    D <- start$variance
    phi <- start$phi
    n <- problem$n
    m <- problem$size
    n_grids <- length(m)
    free <- problem$free
    threshold <- 1e-3
    converged <- FALSE

    # Exam 2 starts counting the 100 convergence iterations after the first four.
    for (iteration in seq_len(104L)) {
        a <- abs(beta) + 1e-6
        derivative <- switch(method,
                             enet = lam * (enet_alpha + (1 - enet_alpha) * a),
                             scad = scad.deriv(a, lam),
                             mcp = mcp.deriv(a, lam),
                             rep(lam, length(a)))
        normal <- problem$xx
        diag(normal) <- diag(normal) + phi * pmin(1e8, n * derivative * start$weights / a)
        next_beta <- drop(solve(normal, problem$xy - drop(crossprod(problem$gx, b))))
        if (lam > 0)
            next_beta[free[abs(next_beta[free]) < threshold]] <- 0

        residual_by_grid <- problem$gy - drop(problem$gx %*% next_beta)
        # 网格方差为零时随机截距退化为零，保留这一边界避免反复激活。
        next_b <- numeric(n_grids)
        next_D <- 0
        if (D > 0) {
            precision <- 1 / D
            next_b <- residual_by_grid / (m + phi * min(precision, 1e8))
            if (sqrt(sum(next_b^2)) > n_grids * threshold) {
                next_D <- 1 / (n / phi + precision) + mean(next_b^2)
            } else {
                next_b[] <- 0
            }
        }

        rss <- problem$yy - 2 * sum(problem$xy * next_beta) +
            sum(next_beta * drop(problem$xx %*% next_beta)) -
            2 * sum(next_b * residual_by_grid) + sum(m * next_b^2)
        next_phi <- rss / n
        if (!is.finite(next_phi) || next_phi <= 0 || !is.finite(next_D) || next_D > 30)
            return(NULL)

        change <- sum((next_beta - beta)^2) + (next_D - D)^2
        beta <- next_beta
        b <- next_b
        D <- next_D
        phi <- next_phi
        if (change <= 1e-4) {
            converged <- TRUE
            break
        }
    }
    if (!converged) return(NULL)

    # 与 Exam 2 的 ics[[3]] 一致，固定截距和生态省控制项始终计入维数。
    fixed_dimension <- length(beta) - length(free) + sum(beta[free] != 0)
    bic <- n * (log(2 * pi * phi) + 1) + log(n) * fixed_dimension +
        log(n_grids) * (D > 0)
    list(beta = setNames(beta, problem$column_names),
         b = setNames(b, problem$levels), lambda = lam, bic = bic,
         grid_variance = D, residual_variance = phi)
}

fit_rpql_penalties <- function(X, y, block, fm, free, lam_num = 50L, enet_alpha = 0.5) {
    setup_start <- proc.time()[["elapsed"]]
    n <- length(y)
    group_id <- as.integer(block)
    problem <- list(n = n, size = tabulate(group_id, nlevels(block)), free = free,
                    xx = crossprod(X), xy = drop(crossprod(X, y)), yy = sum(y^2),
                    gx = rowsum(X, group_id, reorder = TRUE),
                    gy = drop(rowsum(y, group_id, reorder = TRUE)),
                    column_names = colnames(X), levels = levels(block))
    lambda_grid <- round(10^seq(-4, min(log10(sd(y) * n), 3), length.out = lam_num), 6)
    methods <- c("lasso", "adl", "enet", "scad", "mcp")
    setup_sec <- proc.time()[["elapsed"]] - setup_start

    result <- setNames(vector("list", length(methods)), methods)
    for (method in methods) {
        method_start <- proc.time()[["elapsed"]]
        pilot <- build.start.fit(fm, gamma = if (method == "adl") 2 else 0)
        weights <- rep(0, ncol(X))
        weights[free] <- pilot$pen.weights$fixed[free]
        start <- list(beta = pilot$fixef, b = drop(pilot$ranef[[1L]][levels(block), , drop = FALSE]),
                      variance = as.numeric(pilot$ran.cov[[1L]]),
                      phi = mean((y - drop(X %*% pilot$fixef))^2), weights = weights)

        best <- NULL
        n_converged <- 0L
        for (lam in lambda_grid) {
            fit <- fit_grid_rpql(problem, start, method, lambda = c(lam, 0), enet_alpha = enet_alpha)
            if (is.null(fit) || !is.finite(fit$bic)) next

            n_converged <- n_converged + 1L
            if (is.null(best) || fit$bic < best$bic) best <- fit
        }
        if (is.null(best))
            stop(sprintf("%s 的 RPQL 路径没有 BIC 有限的已收敛拟合。", method))

        best$n_converged <- n_converged
        best$fit_sec <- setup_sec + (proc.time()[["elapsed"]] - method_start)
        result[[method]] <- best
    }
    result
}

build.start.fit <- function(lme4.fit, id = NULL, gamma = 0, cov.groups = NULL) {
	if(!(class(lme4.fit)[1] %in% c("glmerMod","lmerMod", "mer", "lmer"))) stop("lme4.fit must be fit from the lme4 package. Thanks")

	out <- list(fixef = fixef(lme4.fit)+1e-4)
	get.ranefs <- as.list(ranef(lme4.fit))
	for(k in 1:length(get.ranefs)) { get.ranefs[[k]] <- as.matrix(get.ranefs[[k]]) }
	if(!is.null(id)) names(get.ranefs) <- names(id)
	out$ranef <- get.ranefs
	out$cov.groups <- cov.groups
	
	get.varcors <- vector("list", length(get.ranefs)); names(get.varcors) <- names(get.ranefs)
	for(k in 1:length(get.ranefs)) { 
		get.varcors[[k]] <- VarCorr(lme4.fit)[[k]]+1e-4
		}
	out$ran.cov <- get.varcors

	
	if(length(gamma) == 1) gamma <- rep(gamma,2)
	#cat("Building adaptive lasso weights...\n")
	if(is.null(cov.groups)) out$pen.weights <- list(fixed = 1/abs(out$fixef)^gamma[1])
	if(!is.null(cov.groups)) {
		make.adl.weights <- (1/unlist(lapply(split(out$fixef,cov.groups), l2.norm)))[cov.groups] ## Split by cov.groups, calc L2 norm for each, convert to vector, then expand back...awesome!
		names(make.adl.weights) <- names(out$fixef)
		out$pen.weights <- list(fixed = make.adl.weights^gamma[1]) 
		}

	out$pen.weights$random <- vector("list", length(get.ranefs))
	names(out$pen.weights$random) <- names(get.ranefs)
	for(k in 1:length(get.ranefs)) { out$pen.weights$random[[k]] <- 1/diag(out$ran.cov[[k]]^gamma[2]) }
	
	return(out)
	}


## The marginal logL is calculated using Monte Carlo integration, exploiting the fact that conditional on all the random effects, all obs are independent. So generate a whole bunch of b's, then for b calculate the likelihood, then average over the b's
calc.marglogL <- function(new.data, fit, B = 1000) {
	if(!all(c("y","X","Z") %in% attributes(new.data)$names)) 
		stop("new.data must be a list containing y, X, Z")
	new.data$X <- as.matrix(new.data$X); n <- nrow(new.data$X); family <- fit$family

	if(any(sapply(new.data$Z,nrow) != n)) 
		stop("The number of rows in each element of new.data$Z should be equal to the number of rows in new.data$X. Thanks.")

	get.ncol.Z <- sapply(new.data$Z,ncol); get.ncol.D <- sapply(fit$ran.cov,ncol)
	if(any(get.ncol.Z != get.ncol.D)) 
		stop("The number of columns in each in the list new.data$Z should equal to dimension of the corresponding element in the list fit$ran.cov. Thanks.")
	rm(get.ncol.Z, get.ncol.D)
	for(k in 1:length(D)) { new.data$Z[[k]] <- as.matrix(new.data$Z[[k]]) }

	
	loglik <- numeric(B); 
	## Generate random effects
	get.nonzero.D <- genb <- vector("list",length(fit$ran.cov)); 
	for(k in 1:length(fit$ran.cov)) { 
		get.nonzero.D[[k]] <- which(diag(fit$ran.cov[[k]]) > 0)
		genb[[k]] <- matrix(0, B, ncol(new.data$Z[[k]]))
		genb[[k]][,get.nonzero.D[[k]]] <- rmvnorm(B, mean = rep(0,length(get.nonzero.D[[k]])), as.matrix(fit$ran.cov[[k]][get.nonzero.D[[k]],get.nonzero.D[[k]]]))
		}


	eta <- new.data$X%*%fit$fixef + fit$offset
	for(t in 1:B) {
		eta2 <- eta
		for(k in 1:length(fit$ran.cov)) { eta2 <- eta2 + new.data$Z[[k]]%*%genb[[k]][t,] }
		
		if(family$family[1] == "gaussian") tmp.loglik <- dnorm(new.data$y, mean = eta2, sd=sqrt(fit$phi), log = TRUE)
		if(family$family[1] == "Gamma") tmp.loglik <- (dgamma(new.data$y, shape = fit$shape, scale = family$linkinv(eta2)/fit$shape, log = TRUE))
		if(family$family[1] == "poisson") tmp.loglik <- (dpois(new.data$y, lambda=family$linkinv(eta2), log = TRUE))
		if(family$family[1] == "binomial") tmp.loglik <- (dbinom(new.data$y, size=fit$trial.size, prob=family$linkinv(eta2), log = TRUE))
		if(family$family[1] == "negative.binomial") tmp.loglik <- (dnbinom(new.data$y, mu=family$linkinv(eta2), size=1/fit$phi, log = TRUE))
		if(family$family[1] == "LOGNO") tmp.loglik <- (dlnorm(new.data$y, meanlog=eta, sdlog=sqrt(fit$phi), log=TRUE))
		if(family$family[1] == "ZIP") tmp.loglik <- (dZIP(new.data$y, mu=family$mu.linkinv(eta2), sigma=fit$zeroprob, log=TRUE))

		tmp.loglik[!is.finite(tmp.loglik)] <- NA
		loglik[t] <- exp(sum(tmp.loglik,na.rm=TRUE))
		} 
	
	return(mean(loglik[is.finite(loglik)]))
	}


## Dataset generation for GLMM
## Intercept must be manually included in X and Z if desired
#id = list(cluster = rep(1:n,each=m), cluster2 = id2); beta = true.beta; D = list(cluster = true.D, cluster2 = true.D2); trial.size = 1; family = "binomial"; phi = NULL; upper.count = Inf
gendat.glmm <- function(id, X, beta, Z, D, trial.size = 1, family = gaussian(), phi = NULL, shape = NULL, zeroprob = NULL, upper.count = Inf) {
	X <- as.matrix(X); n <- nrow(X)
	if(ncol(X) != length(beta)) 
		stop("The number of columns in X should be equal to the length of beta. Thanks")
	
	if(sum(X[,1]) != nrow(X)) 
		warning("Has an intercept column being included in X?")
	if(!is.list(id) || !is.list(D) || !is.list(Z)) 
		stop("Please supply id, Z, D, as lists. The elements in the three lists corresponding to a vector of IDs, and the model matrix and the random effects covariance matrix for those IDs, respectively. Please see the help file for further details. ")
	if(length(unique(length(id),length(D),length(Z))) != 1) 
		stop("The number of elements in the lists id, D, and Z should be the same. Thanks.")

	get.dims.D <- sapply(D, ncol); get.ncol.Z <- sapply(Z, ncol)
	if(any(get.dims.D!=get.ncol.Z)) 
		stop("The dimension of each element in the list D should be equal to the number of columns in the corresponding element of list Z. Thanks.")

		
	get.lengths.id <- sapply(id,length)
	if(any(get.lengths.id!=nrow(X))) 
		stop("The length of each element in the list id should be equal to the number of rows in X and Z. Thanks.")
	rm(get.lengths.id,get.dims.D, get.ncol.Z)

	
	if(!(family$family[1] %in% c("gaussian","poisson","binomial","negative.binomial","Gamma","LOGNO","ZIP"))) 
		stop("Current version does not permit specified family. Sorry!")
	if(family$family[1] == "Gamma" & is.null(shape)) 
		stop("Please supply shape parameter for the Gamma family (Variance = mu^2/shape).") 
	if(family$family[1] == "negative.binomial" & is.null(phi)) 
		stop("Please supply the overdispersion parameter phi for the negative binomial family; note the variance is parameterized as V = mu + phi*mu^2.") 
	if(family$family[1] == "gaussian" & is.null(phi)) 
		stop("Please supply the variance parameter phi for the Gaussian family; note the variance is parameterized as V = phi.") 
	if(family$family[1] == "LOGNO" & is.null(phi)) 
		stop("Please supply the variance parameter phi for the lognormal family; note the variance is parameterized as V = phi on the log scale).") 
	if(family$family[1] == "ZIP" & is.null(zeroprob)) 
		stop("Please supply zeroprob, the probability for obtaining a structural zero, for the ZIP family.") 
	
	if(is.null(colnames(X))) colnames(X) <- paste("x",1:ncol(X),sep="")
	for(k in 1:length(Z)) { colnames(Z[[k]]) <- paste("z",k,1:ncol(Z[[k]]),sep="") }

	get.n.id <- numeric(length(id)); for(k in 1:length(id)) { get.n.id[k] <- length(unique(id[[k]])) }
	
	for(k in 1:length(D)) { D[[k]] <- as.matrix(D[[k]]); Z[[k]] <- as.matrix(Z[[k]]) }
	for(k in 1:length(id)) { id[[k]] <- as.integer(id[[k]]) }

	
	## Generate random effects
	get.nonzero.D <- true.b <- vector("list",length(D)); 
	for(k in 1:length(true.b)) { 
		get.nonzero.D[[k]] <- which(diag(D[[k]]) > 0)
		true.b[[k]] <- matrix(0, nrow = get.n.id[k], ncol = ncol(Z[[k]]))
		true.b[[k]][,get.nonzero.D[[k]]] <- rmvnorm(get.n.id[k], rep(0,length(get.nonzero.D[[k]])), as.matrix(D[[k]][get.nonzero.D[[k]],get.nonzero.D[[k]]]))
		}

		
	## Generate response	
	sim.y <- numeric(n)
	eta <- X%*%beta 
	for(k in 1:length(true.b)) { eta <- eta + rowSums(Z[[k]]*true.b[[k]][id[[k]],]) }

	if(family$family[1] == "gaussian") sim.y <- rnorm(n, mean = eta, sd=sqrt(phi))
	if(family$family[1] == "LOGNO") sim.y <- rlnorm(n, meanlog=eta, sdlog=sqrt(phi))
	if(family$family[1] == "Gamma") sim.y <- rgamma(n, shape=shape, scale=family$linkinv(eta)/shape)
	if(family$family[1] == "binomial") sim.y <- rbinom(n, size=trial.size, prob=family$linkinv(eta))
	for(i in 1:n) {
		if(family$family[1] %in% c("poisson","negative.binomial","ZIP")) { 
			if(family$family[1] == "ZIP") testsim.y <- rZIP(1, mu=family$mu.linkinv(eta[i]), sigma=zeroprob)
			if(family$family[1] == "poisson") testsim.y <- rpois(1, lambda=family$linkinv(eta[i]))
			if(family$family[1] == "negative.binomial") testsim.y <- rnbinom(1, mu=family$linkinv(eta[i]), size=1/phi)
			try.counter <- 0
			
			while(testsim.y > upper.count & try.counter < 5000) {
				if(family$family[1] == "ZIP") testsim.y <- rZIP(1, mu=family$mu.linkinv(eta[i]), sigma=zeroprob)
				if(family$family[1] == "poisson") testsim.y <- rpois(1, lambda=family$linkinv(eta[i]))
				if(family$family[1] == "negative.binomial") testsim.y <- rnbinom(1, mu=family$linkinv(eta[i]), size=1/phi)
				try.counter <- try.counter + 1
				}
			sim.y[i] <- testsim.y
			}		
		}

		
	out <- list(y = sim.y, id = id, X = X, Z = Z, beta = beta, b = true.b, D = D, phi = phi, shape = shape, zeroprob = zeroprob, trial.size = trial.size, family = family, nonzero.beta = which(beta!=0), nonzero.b = get.nonzero.D)
	names(out$b) <- names(out$nonzero.b) <- names(D)
	
	return(out)
	}

	
	
l2.norm <- function(x) { sqrt(sum(x^2)) }	


lseq <- function (from, to, length, decreasing = FALSE) {
	stopifnot(from > 0)
	out <- 10^(seq(log10(from), log10(to), length.out = length))
	out <- out[order(out, decreasing = decreasing)]; 
	return(out)
	}

	
## First deriative of MC+ penalty
mcp.deriv <- function(x, lambda, gamma = 2) {
	x2 <- abs(x)
	help1 <- sapply(x2, function(theta) { lambda*(1 - theta/(gamma*(lambda+1e-8))) } )
	out <- help1*(x2 < gamma*lambda) + 0*(x2 >= gamma*lambda)
	return(out)
	}
	

## Create a negative binomial family
nb2 <- function() {
	link <- "log"
	linkfun <- function(mu) log(mu)
	linkinv <- function(eta) pmax(exp(eta), .Machine$double.eps)
	mu.eta <- function(eta) pmax(exp(eta), .Machine$double.eps)
	variance <- function(mu,phi) mu+phi*mu^2
	valideta <- function(eta) TRUE
	validmu <- function(mu) all(mu > 0)
  
	structure(list(family = "negative.binomial", link = "log", linkfun = linkfun, linkinv = linkinv, mu.eta = mu.eta, variance = variance, valideta = valideta, validmu = validmu, name = link), class = "family")
	}


	    
## First deriative of SCAD penalty
scad.deriv <- function(x, lambda, a = 3.7) {
	x2 <- abs(x)
	help1 <- sapply(x2, function(theta) { max(a*lambda-theta,0)/((a-1)*(lambda+1e-8)) } )
	out <- lambda*((x2 <= lambda) + help1*(x2 > lambda))
	return(out)
	}


	
##############
## Hidden functions

## Used only within rpql function
build.start.fit.rpql <- function(fit, id, num.ran, gamma = 0, cov.groups = NULL) {
	length.uniids <- numeric(length(id))
	for(k in 1:length(id)) { 
		length.uniids[k] <- length(unique(id[[k]])) 
		}
# 	print(class(fit))
		
	if(class(fit)[1] %in% c("glmerMod","lmerMod")) 
		get.fit <- build.start.fit(lme4.fit = fit, gamma = gamma, cov.groups = cov.groups)
	if(class(fit)[1] %in% c("glm","lm")) {
		get.fit <- list(fixef = fit$coefficients, ranef = vector("list",length(id)), ran.cov = vector("list",length(id)))
		for(k in 1:length(get.fit$ranef)) { 
			get.fit$ranef[[k]] <- matrix(0.01,length.uniids[k],num.ran[k]) 
			get.fit$ran.cov[[k]] <- diag(x = 1, nrow = num.ran[k]) 
			}
		names(get.fit$ranef) <- names(get.fit$ran.cov) <- names(id)	
		}
		
		
	return(get.fit)
	}


## Generate starting values for the fixed effects by fitting a lme4 object with a small number of iterations
## For binomial and gaussian data, starting using a straight glm and setting ranef = list(cluster = matrix(0.01,n,9), ran.cov = list(cluster = diag(x = 0.5, nrow = 9))) works
start.fixed <- function(y, X, Z, id, family = gaussian(), offset = NULL, trial.size = 1) {
	make.dat <- data.frame(y, do.call(cbind,Z), X, do.call(cbind,id))
	restring1 <- paste(paste(colnames(X),collapse="+"),"-1")
	for(k in 1:length(id)) { 
		restring1 <- paste(restring1, "+ (",paste0(colnames(Z[[k]]),collapse="+"),"-1|",names(id)[k],")")
		}
	
	if(family$family[1] == "gaussian") {
		restring1 <- paste(paste(colnames(X),collapse="+"),"-1")
		restring2 <- reformulate(restring1, response = "y")		
		final.fit <- suppressWarnings(lm(restring2, offset = offset, data = make.dat))
		}
		
	if(family$family[1] == "binomial") {
		restring1 <- paste(paste(colnames(X),collapse="+"),"-1")
		restring2 <- as.formula(paste("cbind(y,trial.size-y) ~", restring1))
 		final.fit <- suppressWarnings(glm(restring2, family = family, offset = offset, data = make.dat))
# 		final.fit <- suppressWarnings(glmer(restring2, family = family, offset = offset, data = make.dat, control = glmerControl(optCtrl=list(maxfun=10))))
		}
	
	if(family$family[1] %in% c("ZIP","poisson")) {
		restring2 <- reformulate(restring1, response = "y")		
		final.fit <- suppressWarnings(glmer(restring2, family = poisson(), offset = offset, data = make.dat, control = glmerControl(optCtrl=list(maxfun=10))))
		}
		
	if(family$family[1] %in% c("Gamma")) {
		restring2 <- reformulate(restring1, response = "y")		
		final.fit <- suppressWarnings(glmer(restring2, family = Gamma(), offset = offset, data = make.dat, control = glmerControl(optCtrl=list(maxfun=10))))
		}

	if(family$family[1] %in% c("LOGNO")) {
		restring2 <- as.formula(paste("log(y) ~", restring1))
		final.fit <- suppressWarnings(lmer(restring2, REML = FALSE, offset = offset, data = make.dat, control = lmerControl(optCtrl=list(maxfun=10))))
		}
	
	if(family$family[1] %in% c("negative.binomial")) {
		restring2 <- reformulate(restring1, response = "y")		
		final.fit <- suppressWarnings(glmer.nb(restring2, offset = offset, data = make.dat, control = glmerControl(optCtrl=list(maxfun=10))))
		}

	return(final.fit)
	}



# ## Evaluate values of penalty functions
# pen.val <- function(beta,lambda,pen.type) {
# 	if(pen.type == "lasso") out <- sum(lambda*abs(beta))
# 	if(pen.type == "scad") { 
# 		a <- 3.7
# 		out <- sum(lambda*abs(beta)*(abs(beta)<lambda) - (beta^2 - 2*3.7*lambda*abs(beta) + lambda^2)/(2*(a-1))*(lambda < abs(beta) & abs(beta) < a*lambda) + lambda^2*(a+1)/2*(abs(beta) > lambda)) }
# 
# 	return(out)
# 	}
	
#### " diag_2.m" ==> diag(D, D, ..., D)
diag_2 <- function(D, n) {
    # D: 矩阵, 随机效应系数服从的协方差矩阵
    # n: 簇的数目, 代表了n个不同的随机效应群
    # 输出: G = diag(D, D, ..., D), n个D组成的块对角矩阵
    p <- dim(D)[1]; q <- dim(D)[2] # D是方阵, 二者相同
    # 防止出现矩阵退化为一个数
    if (p != 1 & q != 1) {
        G <- matrix(0, nrow = p * n, ncol = q * n)
        # diag(D, D, ..., D)
        for (i in 1:n) {
            G[(p * (i - 1) + 1):(p * i), (q * (i - 1) + 1):(q * i)] = D
        }
    } else {
        G <- diag(drop(D), n)
    }
    return(G)
}
# D <- matrix(1:9, ncol = 3)
# diag_2(D, 4)





# 仿真中生成不同形式协方差阵(随机效应)
Choose_D0 <- function(Di = 1, k = 4) {
    if (Di == 1) { 
        D <- 1 * diag(1, k)
    } else if (Di == 2) {
        D <- diag(c(1.4, 1.2, 0.4, 1))
    } else if (Di == 3) {
        D <- matrix(c(1.4, 0.4, 0, 0.8, 0.4, 1.2, 0, 0,
                      0, 0, 0.1, 0.2, 0.8, 0, 0.2, 1), ncol = k)
    } else if (Di == 4) {
        D <- matrix(c(1.4, 0.4, 0.6, 0.8, 0.4, 1.2, 0.2, 0.6,
                      0.6, 0.2, 0.4, 0.2, 0.8, 0.6, 0.2, 1), ncol = k)
    } else if (Di > 4 & k > 4) {
        D <- matrix(rnorm(k * k), ncol = k) + diag(k)
    }
    return(D)
}

# Choose_D0(Di = 1, k = 4)

	
