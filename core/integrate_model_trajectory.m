function traj_mdl = integrate_model_trajectory(model_rhs, x0, t_start, mdl_dt, n_steps)
% Integrate from model time t_start; n_steps includes the initial state.
traj_mdl = zeros(numel(x0), n_steps);
traj_mdl(:,1) = x0;
t = t_start;
for k = 2:n_steps
  traj_mdl(:,k) = rk4_step(model_rhs, traj_mdl(:,k-1), t, mdl_dt);
  t = t + mdl_dt;
end
end

function x_next = rk4_step(f, x_now, t, dt)
k1 = f(x_now, t);
k2 = f(x_now + 0.5 * dt * k1, t + 0.5 * dt);
k3 = f(x_now + 0.5 * dt * k2, t + 0.5 * dt);
k4 = f(x_now + dt * k3, t + dt);
x_next = x_now + dt/6 * (k1 + 2*k2 + 2*k3 + k4);
end
