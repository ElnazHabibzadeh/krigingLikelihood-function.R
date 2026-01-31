krigingLikelihood <- function(
  x,                  # بردار پارامترها: log10(θ)، log10(λ)، p (اگر optimizeP=TRUE)
  AX,                 # آرایه فاصله‌ها (k × n×n)
  Ay,                 # بردار پاسخ‌ها y
  optimizeP = FALSE,  # آیا p بهینه‌سازی شود؟
  useLambda = TRUE,   # آیا nugget/λ استفاده شود؟
  penval = 1e8        # مقدار جریمه برای تنظیمات نامعتبر
) {
  
  ## (L-1) Starting Points - استخراج و تبدیل پارامترها به مقیاس اصلی
  nx <- nrow(AX)                        # تعداد ابعاد k
  theta <- 10^x[1:nx]                   # θ_j = 10^{θ_0} (معادله 4.16)
  
  if (optimizeP) {
    # اگر p بهینه‌سازی شود، فاصله‌ها را به توان p جدید برسان
    AX <- abs(AX)^(x[(nx + 1):(2 * nx)])
  }
  
  lambda <- 0
  if (useLambda) {
    lambda <- 10^x[length(x)]           # λ = 10^{λ_0} (معادله 4.17)
  }
  
  n <- dim(Ay)[1]                       # تعداد نقاط نمونه
  
  ## (L-2) Correlation Matrix Psi - ساخت ماتریس همبستگی Φ
  Psi <- exp(-matrix(colSums(theta * AX), n, n))   # exp(-θ * |distance|^p)
  
  if (useLambda) {
    Psi <- Psi + diag(lambda, n)        # اضافه کردن nugget: Φ + λI
  }
  
  ## (L-3) Cholesky decomposition - تجزیه Cholesky برای پایداری عددی
  cholPsi <- try(chol(Psi), TRUE)
  
  ## (L-4) Determinant - لگاریتم دترمینان (پایدارتر و سریع‌تر)
  LnDetPsi <- 2 * sum(log(abs(diag(cholPsi))))
  
  ## (L-5.1) Psi Inverted - معکوس ماتریس با chol2inv
  Psinv <- try(chol2inv(cholPsi), TRUE)
  psisum <- sum(Psinv)
  
  ## (L-5.2) Mean - تخمین میانگین μ (معادله 4.5)
  mu <- sum(Psinv %*% Ay) / psisum
  
  ## (L-5.3) yoneMu, SigmaSqr - باقی‌مانده‌ها و واریانس
  yonemu <- Ay - mu
  SigmaSqr <- (t(yonemu) %*% Psinv %*% yonemu) / n   # σ² (معادله 4.6)
  
  ## (L-5.4) Log Likelihood - منفی لگاریتم احتمال متمرکز (معادله 4.7)
  NegLnLike <- n * log(SigmaSqr) + LnDetPsi
  
  ## (L-5.5) Compile Result - برگرداندن لیست نتایج
  list(
    NegLnLike = NegLnLike,      # مقدار منفی لگاریتم احتمال (هدف کمینه‌سازی)
    Psi       = Psi,            # ماتریس همبستگی Φ
    Psinv     = Psinv,          # معکوس Φ
    mu        = mu,             # میانگین تخمینی
    yonemu    = yonemu,         # y - μ
    ssq       = SigmaSqr        # واریانس مدل σ²
  )
}
