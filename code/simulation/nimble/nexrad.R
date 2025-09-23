# Define the Nimble model
nimble_code <- nimbleCode({
  sd_obs ~ T(dnorm(0, sd = 2), 0,)
  tau ~ dgamma(3,1.5)
  alpha_wind[1] ~ dnorm(0, sd = 1)
  alpha_wind[2] ~ dnorm(0, sd = 1)
  alpha_north ~ dnorm(0, sd = 1)
  b0 ~ dnorm(0, sd = 2)
  # 1. Latent landscape values (to be estimated)
 
  latent[1:n_global] ~ dcar_normal(
    adj[1:3782],
    wts[1:3782],
    latent_n_count[1:506],
    tau,
    zero_mean = 0
  )
    #latent[1:n_global] <- latent_beta+ (latent_spatial[1:n_global] * 1/sqrt(tau))
  # 2. Wind / northward effect parameters,
  #  these end up getting multiplied by
  #  some direcitonal vectors so that
  #  going southward is harder and 
  #  northward is easier (as as example)
    flow_x[1:n_global] <- alpha_wind[1] * wind_u[1:n_global]
    flow_y[1:n_global] <- alpha_wind[2] * wind_v[1:n_global] 
  # 3. Transition probabilities (softmax over neighbors)
  for (fi in 1:N) {
    # neighbors of focal cell i (indices into latent)
    score[fi,1] <- 0#beta_focal
    for (j in 2:9) {
      # Project flow onto neighbor direction
      score[fi,j] <- b0+ dir_vec[j,1]*flow_x[
        focal_nb_ids[fi,j]
      ] + dir_vec[j,2]*flow_y[
        focal_nb_ids[fi,j]
      ] + 
      alpha_north * north_vec[j]
    }
    # Softmax to get probabilities
    transition_prob[fi,1:9] <-  softmax(score[fi, 1:n_neighbors])
  }
  
  # 4. Blurred landscape (observed)
  for(s in 1:N){
    for(j in 1:counts[s]){
      tmp_mu[s,j] <- 
        latent[latent_ids[source_index[starts[s]+j-1]]] *
        transition_prob[
          source_index[starts[s]+j-1],
          neighbor_col[starts[s]+j-1]
        ]
    }
    blurred_obs[s] ~ dnorm(
      sum(tmp_mu[s,1:counts[s]]),
      sd = sd_obs
    )
  }
  
})
