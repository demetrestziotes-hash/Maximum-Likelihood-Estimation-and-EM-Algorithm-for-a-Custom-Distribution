### Maximum Likelihood Estimation and EM Algorithm for a Custom Distribution

**Description**
This R script performs Maximum Likelihood Estimation (MLE) for a custom probability distribution with the following Probability Density Function (PDF):

$$f(x; \theta) = \frac{\theta^2(1+x)}{\theta+1} e^{-\theta x}$$

*(for x > 0, θ > 0)*. 

It utilizes grouped data (frequencies in specific intervals) to estimate the parameter θ via the Newton-Raphson method and the Expectation-Maximization (EM) algorithm. It also includes bootstrapping for confidence intervals and a Monte Carlo EM (MCEM) implementation using simulated truncated samples.
