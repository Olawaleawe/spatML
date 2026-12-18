## Learner registry ------------------------------------------------------------

.learner_table <- data.frame(
  learner = c("ranger", "randomForest", "xgboost", "gbm", "glmnet", "svm", "nnet",
              "gam", "rpart", "knn", "lm", "glm"),
  package = c("ranger", "randomForest", "xgboost", "gbm", "glmnet", "e1071", "nnet",
              "mgcv", "rpart", "(none)", "stats", "stats"),
  family = c("Random forest", "Random forest", "Gradient boosting", "Gradient boosting",
             "Penalised regression", "Support vector machine", "Neural network",
             "Generalised additive model", "Regression/classification tree",
             "Nearest neighbours", "Linear model", "Generalised linear model"),
  regression = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE),
  classification = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE),
  key_arguments = c("num.trees, mtry, min.node.size, quantreg",
                    "ntree, mtry, nodesize",
                    "nrounds, eta, max_depth, subsample, colsample_bytree",
                    "n.trees, interaction.depth, shrinkage, n.minobsinnode",
                    "alpha (0 ridge to 1 lasso), nfolds",
                    "kernel, cost, gamma, epsilon",
                    "size, decay (default 0.3), maxit",
                    "formula terms such as s(x, y); method",
                    "cp, minsplit, maxdepth",
                    "k",
                    "(none)", "family"),
  stringsAsFactors = FALSE)

#' Available machine learning algorithms
#'
#' Lists the learners that \code{\link{spat_ml}} can fit, the package that
#' provides each one, the tasks it supports, its main tuning arguments
#' (passed through \code{...} of \code{spat_ml()}) and whether that package
#' is installed.
#'
#' @return A data frame with one row per learner.
#' @examples
#' spat_learners()
#' @export
spat_learners <- function() {
  out <- .learner_table
  out$installed <- vapply(out$package, function(p) {
    p %in% c("(none)", "stats") || requireNamespace(p, quietly = TRUE)
  }, logical(1))
  out
}

.need <- function(pkg, learner) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("algorithm '", learner, "' requires the '", pkg, "' package.", call. = FALSE)
  }
}

## Numeric design matrix that is reproducible on new data.
.design_fit <- function(formula, data) {
  tt <- stats::delete.response(terms(formula, data = data))
  mf <- model.frame(tt, data)
  X <- stats::model.matrix(tt, mf)
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  list(terms = tt, xlev = stats::.getXlevels(tt, mf), cols = colnames(X), X = X)
}

.design_new <- function(d, newdata) {
  mf <- model.frame(d$terms, newdata, xlev = d$xlev, na.action = stats::na.pass)
  X <- stats::model.matrix(d$terms, mf)
  X[, d$cols, drop = FALSE]
}

.yvec <- function(formula, data, task, positive = NULL) {
  y <- eval(formula[[2]], data, environment(formula))
  if (task == "classification") {
    y <- as.factor(y)
    return(as.integer(y == (positive %||% levels(y)[2])))
  }
  as.numeric(y)
}

## Build a learner: a list with fit(formula, data, ...) and
## predict(object, newdata) returning numeric predictions (regression) or the
## probability of the positive class (classification).
.make_learner <- function(algorithm, task = "regression", ...) {
  dots <- list(...)
  if (is.list(algorithm)) {
    if (!all(c("fit", "predict") %in% names(algorithm)) ||
        !is.function(algorithm$fit) || !is.function(algorithm$predict)) {
      stop("a custom learner must be a list with functions 'fit' and 'predict'.",
           call. = FALSE)
    }
    algorithm$label <- algorithm$label %||% "custom"
    algorithm$args <- dots
    return(algorithm)
  }
  if (identical(algorithm, "rf")) algorithm <- "ranger"
  if (identical(algorithm, "boosting")) algorithm <- "gbm"
  if (!algorithm %in% .learner_table$learner) {
    stop("unknown algorithm '", algorithm, "'. See spat_learners().", call. = FALSE)
  }
  cls <- task == "classification"
  if (cls && !.learner_table$classification[.learner_table$learner == algorithm]) {
    stop("algorithm '", algorithm, "' does not support classification.", call. = FALSE)
  }
  L <- switch(algorithm,
    ranger = {
      .need("ranger", "ranger")
      list(fit = function(formula, data, ...) {
        a <- list(...)
        a$num.trees <- a$num.trees %||% 500
        a$seed <- a$seed %||% sample.int(.Machine$integer.max, 1)
        a$num.threads <- a$num.threads %||% 1
        if (cls) a$probability <- TRUE
        do.call(ranger::ranger, c(list(formula = formula, data = data), a))
      }, predict = function(object, newdata) {
        p <- stats::predict(object, data = newdata, num.threads = 1)$predictions
        if (cls) p[, ncol(p)] else p
      })
    },
    randomForest = {
      .need("randomForest", "randomForest")
      list(fit = function(formula, data, ...) {
        randomForest::randomForest(formula, data = data, ...)
      }, predict = function(object, newdata) {
        if (cls) stats::predict(object, newdata, type = "prob")[, 2]
        else as.numeric(stats::predict(object, newdata))
      })
    },
    xgboost = {
      .need("xgboost", "xgboost")
      list(fit = function(formula, data, nrounds = 200, eta = 0.05, max_depth = 4,
                          subsample = 0.8, colsample_bytree = 0.8, ...) {
        d <- .design_fit(formula, data)
        y <- .yvec(formula, data, task)
        dm <- xgboost::xgb.DMatrix(d$X, label = y)
        params <- c(list(objective = if (cls) "binary:logistic" else "reg:squarederror",
                         eta = eta, max_depth = max_depth, subsample = subsample,
                         colsample_bytree = colsample_bytree, nthread = 1), list(...))
        list(model = xgboost::xgb.train(params = params, data = dm, nrounds = nrounds,
                                        verbose = 0), design = d)
      }, predict = function(object, newdata) {
        X <- .design_new(object$design, newdata)
        as.numeric(stats::predict(object$model, xgboost::xgb.DMatrix(X)))
      })
    },
    gbm = {
      .need("gbm", "gbm")
      list(fit = function(formula, data, n.trees = 300, interaction.depth = 3,
                          shrinkage = 0.05, n.minobsinnode = 5, ...) {
        resp <- .response_vars(formula)
        dd <- data
        rhs <- formula
        if (cls) {
          dd$.y01 <- .yvec(formula, data, task)
          rhs <- stats::update(formula, .y01 ~ .)
          dd[[resp[1]]] <- NULL
        }
        m <- gbm::gbm(rhs, data = dd, distribution = if (cls) "bernoulli" else "gaussian",
                      n.trees = n.trees, interaction.depth = interaction.depth,
                      shrinkage = shrinkage, n.minobsinnode = n.minobsinnode,
                      bag.fraction = 0.8, keep.data = FALSE, verbose = FALSE, ...)
        m
      }, predict = function(object, newdata) {
        as.numeric(stats::predict(object, newdata, n.trees = object$n.trees,
                                  type = if (cls) "response" else "link"))
      })
    },
    glmnet = {
      .need("glmnet", "glmnet")
      list(fit = function(formula, data, alpha = 0.5, nfolds = 5, ...) {
        d <- .design_fit(formula, data)
        y <- .yvec(formula, data, task)
        m <- glmnet::cv.glmnet(d$X, y, alpha = alpha, nfolds = min(nfolds, nrow(d$X)),
                               family = if (cls) "binomial" else "gaussian", ...)
        list(model = m, design = d)
      }, predict = function(object, newdata) {
        X <- .design_new(object$design, newdata)
        as.numeric(stats::predict(object$model, newx = X, s = "lambda.min",
                                  type = "response"))
      })
    },
    svm = {
      .need("e1071", "svm")
      list(fit = function(formula, data, ...) {
        d <- .design_fit(formula, data)
        y <- .yvec(formula, data, task)
        if (cls) y <- factor(y, levels = c(0, 1))
        list(model = e1071::svm(d$X, y, probability = cls, ...), design = d)
      }, predict = function(object, newdata) {
        X <- .design_new(object$design, newdata)
        if (cls) {
          p <- stats::predict(object$model, X, probability = TRUE)
          as.numeric(attr(p, "probabilities")[, "1"])
        } else as.numeric(stats::predict(object$model, X))
      })
    },
    nnet = {
      .need("nnet", "nnet")
      list(fit = function(formula, data, size = 5, decay = 0.3, maxit = 500, ...) {
        d <- .design_fit(formula, data)
        y <- .yvec(formula, data, task)
        mu <- colMeans(d$X); s <- apply(d$X, 2, sd); s[s == 0] <- 1
        Xs <- scale(d$X, mu, s)
        ym <- if (cls) 0 else mean(y); ys <- if (cls) 1 else sd(y)
        m <- nnet::nnet(Xs, (y - ym) / ys, size = size, decay = decay, maxit = maxit,
                        linout = !cls, entropy = cls, trace = FALSE, ...)
        list(model = m, design = d, mu = mu, s = s, ym = ym, ys = ys)
      }, predict = function(object, newdata) {
        X <- scale(.design_new(object$design, newdata), object$mu, object$s)
        as.numeric(stats::predict(object$model, X)) * object$ys + object$ym
      })
    },
    gam = {
      .need("mgcv", "gam")
      list(fit = function(formula, data, ...) {
        if (cls) {
          dd <- data; resp <- .response_vars(formula)[1]
          dd[[resp]] <- .yvec(formula, data, task)
          mgcv::gam(formula, data = dd, family = stats::binomial(), ...)
        } else mgcv::gam(formula, data = data, ...)
      }, predict = function(object, newdata) {
        as.numeric(stats::predict(object, newdata, type = "response"))
      })
    },
    rpart = {
      .need("rpart", "rpart")
      list(fit = function(formula, data, ...) {
        if (cls) {
          dd <- data; resp <- .response_vars(formula)[1]
          dd[[resp]] <- factor(.yvec(formula, data, task), levels = c(0, 1))
          rpart::rpart(formula, data = dd, method = "class", ...)
        } else rpart::rpart(formula, data = data, method = "anova", ...)
      }, predict = function(object, newdata) {
        if (cls) as.numeric(stats::predict(object, newdata, type = "prob")[, "1"])
        else as.numeric(stats::predict(object, newdata))
      })
    },
    knn = list(fit = function(formula, data, k = 10, ...) {
      d <- .design_fit(formula, data)
      mu <- colMeans(d$X); s <- apply(d$X, 2, sd); s[s == 0] <- 1
      list(X = scale(d$X, mu, s), y = .yvec(formula, data, task), k = k, design = d,
           mu = mu, s = s)
    }, predict = function(object, newdata) {
      Xn <- scale(.design_new(object$design, newdata), object$mu, object$s)
      k <- min(object$k, nrow(object$X))
      D <- .dist_sq(Xn, object$X)
      vapply(seq_len(nrow(Xn)), function(i) mean(object$y[order(D[i, ])[seq_len(k)]]),
             numeric(1))
    }),
    lm = list(fit = function(formula, data, ...) lm(formula, data = data, ...),
              predict = function(object, newdata) {
                as.numeric(stats::predict(object, newdata = newdata))
              }),
    glm = list(fit = function(formula, data, ...) {
      if (cls) {
        dd <- data; resp <- .response_vars(formula)[1]
        dd[[resp]] <- .yvec(formula, data, task)
        stats::glm(formula, data = dd, family = stats::binomial(), ...)
      } else stats::glm(formula, data = data, ...)
    }, predict = function(object, newdata) {
      as.numeric(stats::predict(object, newdata = newdata, type = "response"))
    }))
  L$label <- algorithm
  L$args <- dots
  L
}

.dist_sq <- function(A, B) {
  pmax(outer(rowSums(A^2), rowSums(B^2), "+") - 2 * tcrossprod(A, B), 0)
}
