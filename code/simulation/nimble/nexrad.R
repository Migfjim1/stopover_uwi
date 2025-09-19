# Define the Nimble model
nimble_code <- nimbleCode({
  sd_latent ~ dgamma(1,1)
  sd_obs ~ dgamma(1,1)
  alpha_wind[1] ~ dnorm(0, sd = 2)
  alpha_wind[2] ~ dnorm(0, sd = 2)
  alpha_north ~ dnorm(0, sd = 2)
  beta_focal ~ dnorm(0, sd = 2)
  # 1. Latent landscape values (to be estimated)
 
    latent_mu[1:n_global] ~ dcar_normal(
      adj[1:n_global],
      wts[1:n_global],
      latent_n_count[1:n_global],
      tau,
      zero_mean = 0
    )
  for (gi in 1:n_global) {
  latent[gi] ~ dnorm(
    latent_mu[gi],
    sd = sd_latent
  )
  }
  
  # 2. Wind / northward effect parameters,
  #  these end up getting multiplied by
  #  some direcitonal vectors so that
  #  going southward is harder and 
  #  northward is easier (as as example)
  for (gi in 1:n_global){
    flow_x[gi] <- alpha_wind[1] * u[gi]       
    flow_y[gi] <- alpha_wind[2] * v[gi] + alpha_north
  }
  
  # 3. Transition probabilities (softmax over neighbors)
  for (fi in 1:N) {
    # neighbors of focal cell i (indices into latent)
    score[fi,1] <- beta_focal
    for (j in 2:9) {
      # Project flow onto neighbor direction
      score[fi,j] <-  dir_vec[j,1]*flow_x[
        focal_nb_ids[fi,j]
      ] + dir_vec[j,2]*flow_y[
        focal_nb_ids[fi,j]
      ]
    }
    # Softmax to get probabilities
    sum_exp[fi] <- sum(exp(score[fi,1:n_neighbors]))
    for (j in 1:9) {
      transition_prob[fi,j] <- exp(score[fi,j]) / sum_exp[fi]
    }
  }
  
  # 4. Blurred landscape (observed)
  for(s in 1:N){
    long_vec <- nimSeq(from = starts[s], length.out = counts[s])
    
    blurred[s] <- inprod(
      latent[latent_ids[source_index[long_vec]]],
      extract_elements(
        transition_probs,
        source_index[long_vec],
        neighbor_col[long_vec]
      )
    )
    blurred_obs[s] ~ dnorm(blurred[s], sd = sd_obs)
  }

  
})
