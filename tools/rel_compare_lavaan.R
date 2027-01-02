# dwlsmv -- estat reliability on Case E against lavaan and semTools (spec Module 12, Reliability of a sum
# score, Checks, "Whole command" and "Standard error"). A recorded comparison, not part of the suite.
#
# Stata side: StataMP 18, 2026-12-29, commit f4cb44c4, dwlsmv (F1 -> y1-y3) (F2 -> y4-y6), displayed in
# full precision and typed in below. R side: lavaan's own fit and vcov(), the derivation's rl_grad(), and
# semTools' compRelSEM(obs.var = FALSE). Executed 2026-12-29 (R 4.3.3, lavaan 0.6.17, semTools 0.5-6).
# Bounds: value at Stata's estimates 1e-12; at lavaan's, spec 7.2's row for theta (1e-5 + 1e-4 relative);
# standard error, its row for standard errors (1e-8 + 1e-5 relative). Result: 1.1e-16, 5.1e-9, 1.5e-8 relative.
# Run from the repository root.
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek
suppressMessages({library(lavaan); library(semTools)})
q <- readLines("spec/derivations/reliability.qmd"); chunk <- function(nm){a<-which(q==paste0("```{r ",nm,"}")); q[(a+1):(a+which(q[-seq_len(a)]=="```")[1]-1)]}
rl_n<-0L; for(nm in c("rel-core","rel-grad")) for(e in parse(text=chunk(nm))) if(is.call(e)&&identical(e[[1]],as.name("<-"))&&is.call(e[[3]])&&identical(e[[3]][[1]],as.name("function"))) eval(e,globalenv())
d <- read.csv("fixtures/data/case_E.csv"); it <- paste0("y",1:6)
f <- cfa("F1=~y1+y2+y3\nF2=~y4+y5+y6", d[it], ordered=it, estimator="WLSMV")
E <- lavInspect(f,"est"); t<-parTable(f); m <- rl_mod(unclass(E$lambda), unclass(E$psi), lapply(it,\(i) t$est[t$lhs==i&t$op=="|"]))
V <- vcov(f); st <- c(.6438560092583870409,.6747900451610904238,.7386069972785036519); se <- c(.0087795889440752534,.0081199677902850948,.0058193678566646478)
b <- c(.9665467421246403124,.9432410670355805271,.9896002735676887596,.97981903026144479); cat("loadings diff",max(abs(b-c(E$lambda[2:3,1],E$lambda[5:6,2]))),"\n")
# the same at Stata's own estimates
ms <- rl_mod(cbind(c(1,b[1:2],0,0,0),c(0,0,0,1,b[3:4])), matrix(c(.4908230926934967764,.2342366987555105917,.2342366987555105917,.5110852759490175368),2),
 list(c(-.2902826643540104556,.6682092997257231826),c(-.2492078597354282499,.6845942444020414186),c(-.266310613204094937,.7005241959826832288),c(-.28766915909134122,.6378059590683032853),c(-.2600826769924342585,.6414967373378817062),c(-.2673496010312653159,.6414967373378817062)))
sets <- list(F1 = 1:3, F2 = 4:6, total = 1:6)
for(i in 1:3){ I<-sets[[i]]; g<-rl_grad(m,I); G<-setNames(rep(0,ncol(V)),colnames(V))
 for(j in 1:6){ for(c in 1:2) G[paste0(it[j],"|t",c)]<-g$tau[[j]][c]; nm<-paste0(c("F1","F2")[(j>3)+1],"=~",it[j]); if(nm%in%names(G)) G[nm]<-g$Lam[j,(j>3)+1]}
 G["F1~~F1"]<-g$Psi[1,1];G["F2~~F2"]<-g$Psi[2,2];G["F1~~F2"]<-2*g$Psi[1,2]
 s <- sqrt(drop(G %*% V %*% G)); a <- abs(rl_rel(ms, I) - st[i]); b2 <- abs(rl_rel(m, I) - st[i]); cat(names(sets)[i], "value at Stata's estimates", a, " at lavaan's", b2, " SE, relative", s / se[i] - 1, "\n")
 stopifnot(a < 1e-12, b2 < 1e-5 + 1e-4 * st[i], abs(s - se[i]) < 1e-8 + 1e-5 * s) }
u <- unlist(suppressMessages(compRelSEM(f, obs.var = FALSE, ord.scale = TRUE))); cat("semTools minus Stata:", u[1:2] - st[1:2], "\n"); stopifnot(abs(u[1:2] - st[1:2]) < 1e-5 + 1e-4 * st[1:2])
