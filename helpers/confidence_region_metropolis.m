function confidence_region_metropolis(d,mu,sigma,zeta,sigmastep,base)

	npars = length(mu);
	alpha = 0.05;
	zetaguess = sqrt(2*gammaincinv(1-alpha,npars/2));
	if zeta == 0
		zeta = zetaguess
	end

	rootinvsigma = sqrtm(inv(sigma));

function sample = metropolis(current)

	proposal = current + sigmastep*randn(npars,1);
	if min(proposal) < 0
		sample = current;
	elseif mineig(d,proposal,base) < 0
		sample = current;
	else
        exponent_proposal = norm(rootinvsigma*(proposal-mu))^2/2;
        exponent_current = norm(rootinvsigma*(current-mu))^2/2;
        alpha = exp(-(exponent_proposal-exponent_current));
		u = rand();
		if u <= alpha
			sample = proposal;
			nacceptance = nacceptance + 1;
		else
			sample = current;
		end
	end
end

	rho0 = initial_state(d,mu,rootinvsigma,base);
	v = 0.999;
	rho0 = v*rho0 + (1-v)*eye(d^2)/d^2;
	current = real(base*rho0(:));


	ntests = 1000;
	nburn = 1000;
	nstep = 5;
	nacceptance = 0;

	for i=1:nburn
		current = metropolis(current);
	end
	%muaverage = zeros(npars,1);
	ninterval = 0;
	for i=1:ntests
		current = metropolis(current);
	%	muaverage = muaverage + current;
		if norm(rootinvsigma*(current-mu)) <= zeta
			ninterval = ninterval + 1;
		end
		for j=1:nstep
			current = metropolis(current);
		end
	end 
	
	p_acceptance = nacceptance/(nburn+ntests*(nstep+1))
	confidence = ninterval/ntests
	%muaverage = muaverage/ntests

end


function rho = initial_state(d,mu,rootinvsigma,base)

	yalmip('clear');

	rho = sdpvar(d^2,d^2,'hermitian','complex');
	zeta = sdpvar;

	f = base*rho(:) - mu;

	constraints = [rho >= 0, trace(rho) == 1, norm(rootinvsigma*f) <= zeta];

	ops = sdpsettings(sdpsettings,'verbose',0,'solver','sedumi','cachesolvers',1);
	optimize(constraints,zeta,ops);
	rho = value(rho);

end 

function lambda = mineig(d,mu,base)

	yalmip('clear');

	rho = sdpvar(d^2,d^2,'hermitian','complex');
	lambda = sdpvar;

	constraints = [rho - lambda*eye(d^2) >= 0, trace(rho) == 1, base*rho(:) == mu];

	ops = sdpsettings(sdpsettings,'verbose',0,'solver','mosek','cachesolvers',1);
	optimize(constraints,-lambda,ops);
	lambda = value(lambda);

end 
