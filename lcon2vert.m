function [V, nr, nre] = lcon2vert(A, b, Aeq, beq, TOL, checkbounds, options)
% An extension of Michael Kleder's con2vert function, used for finding the 
% vertices of a bounded polyhedron in R^n, given its representation as a set
% of linear constraints. This wrapper extends the capabilities of con2vert to
% also handle cases where the  polyhedron has zero volume in R^n, i.e., where the
% polyhedron is defined by both equality and inequality constraints.
% 
% SYNTAX:
%
%  [V, nr, nre] = lcon2vert(A, b, Aeq, beq, TOL)
%
% The rows of the N x n matrix V are a series of N vertices of the polyhedron
% in R^n, defined by the linear constraints
%  
%   A*x  <= b
%   Aeq*x = beq
%
% By default, Aeq = beq = [], implying no equality constraints. The output "nr"
% lists non-redundant inequality constraints, and "nre" lists non-redundant 
% equality constraints.
%
% The optional TOL argument is a tolerance used for both rank-estimation and 
% for testing feasibility of the equality constraints. Default = 1e-10. 
% The default can also be obtained by passing TOL = [];
%
% NOTE: It is important that the region specified by the inequality system A*x <= b
% have non-zero volume in R^n. For example, A = b = [1;-1] is not legal input data, 
% because the only solution to A*x <= b is x = 1, which has zero volume in R^1. The
% proper way to express a zero-volume region is with the addition of
% equality constraint data, as for example Aeq = 1, beq = 1, A = 1, b = 100.
%
% EXAMPLE: 
%
% The 3D region defined by x+y+z = 1, x >= 0, y >= 0, z >= 0
% is described by the following constraint data.
%
%     A =
% 
%         0.4082   -0.8165    0.4082
%         0.4082    0.4082   -0.8165
%        -0.8165    0.4082    0.4082
% 
% 
%     b =
% 
%         0.4082
%         0.4082
%         0.4082
% 
% 
%     Aeq =
% 
%         0.5774    0.5774    0.5774
% 
% 
%     beq =
% 
%         0.5774
%
%
%  >> V = lcon2vert(A, b, Aeq, beq)
%
%         V =
% 
%             1.0000    0.0000    0.0000
%             0.0000    0.0000    1.0000
%            -0.0000    1.0000    0.0000
%
% See also: polyhedron.qlcon2vert polyhedron.vert2lcon

% Modified by Paul Wintz, 2025. 
% * Improved error handling if all constraints are empty. 
% * Fix code alignments and added "end" at end of each function. 
    arguments(Input)
        A (:, :) double;
        b (:, 1) double;
        Aeq (:, :) double = [];
        beq (:, 1) double = [];
        TOL (1, 1) double = 1e-10;
        checkbounds logical = true;
        options.verbose = false;
    end % End of Input arguments block

    % ╭─────────────────────────────────────────────────────╮
    % │             Initialize Output Arguments             │
    % ╰─────────────────────────────────────────────────────╯
    nr  = []; % Non-redundant inequality constraints.
    nre = []; % Non-redundant equality constraints.

    % ╭──────────────────────────────────────────────────╮
    % │             Initial argument parsing             │
    % ╰──────────────────────────────────────────────────╯
    assert(nargin() ~= 3, "Cannot use 3 input arguments. If Aeq is given, beq must be also.");

    if xor(isempty(A), isempty(b)) 
        error('Since argument A specified, b must also be specified');
    end
        
    if xor(isempty(Aeq), isempty(beq)) 
        error('Since argument Aeq specified, beq must also be specified');
    end
    
    nn = max(size(A, 2)*~isempty(A), size(Aeq, 2)*~isempty(Aeq));

    if ~isempty(A) && ~isempty(Aeq)
        assert(size(A, 2) == size(Aeq, 2), 'size(A) = %s and size(Aeq) = %s must have the same number of columns if both non-empty', mat2str(size(A)), mat2str(size(Aeq)));
    end
    
    is_inequality_constrained = ~isempty(A);  
    is_equality_constrained   = ~isempty(Aeq);

    if options.verbose 
        pwintz.strings.format("is_inequality_constrained = %d, is_equality_constrained = %d. A = %.2f, Aeq = %.2f", is_inequality_constrained, is_equality_constrained, A, Aeq)
    end

    [A, b]     = rownormalize(A, b);
    [Aeq, beq] = rownormalize(Aeq, beq);

    if is_equality_constrained && nargout > 2
        [~, nre] = lindep([Aeq, beq].', TOL); 
            
        if ~isempty(nre) % Reduce the equality constraints
            Aeq = Aeq(nre,:);
            beq = beq(nre);
        else    
            if options.verbose 
                disp("Setting is_equality_constrained = false because all of the equality constraints were redundant.");
            end
            is_equality_constrained = false;
        end
    end
        
    % ╭──────────────────────────────────────────────────────────────────────────────────╮
    % │             Find 1 solution to equality constraints within tolerance             │
    % ╰──────────────────────────────────────────────────────────────────────────────────╯
    if is_equality_constrained
        if options.verbose 
            disp("Checking equality constraints");
        end
        
        % Use the psuedoinverse to get the least squares solution to A_eq * x = b. 
        x0 = pinv(Aeq)*beq;

        if norm(Aeq*x0-beq) > TOL*norm(beq)  % infeasible
            if options.verbose 
                disp("The inequality constraints were infeasible because the least squares solution x to A_eq*x = b_eq is not a solution to A_eq * x = b_eq (within tolerance).");
            end
            nre = []; 
            nr  = []; % All constraints redundant for empty polytopes
            V   = []; 
            return;
        end

        % Find an othonormal basis for the null space of A_eq, using SVD. 
        % If the null space is empty, then A_eq is full column rank, so 
        Neq = null(Aeq);  

        if isempty(Neq)
            
            if is_inequality_constrained && ~all(A*x0 <= b)
                if options.verbose 
                    disp("The equality constraints permit a single point, but that point does not satisfy the inequality constraints.");
                end
                
                nre = []; 
                nr = []; % All constraints redundant for empty polytopes
                V  = []; 
                return;              
                
            else % inequality constraints all satisfied, including vacuously
                if options.verbose 
                    disp("The equality constraints permit a single point and that point satisfies the inequality constraints.");
                end

                V = x0(:).'; 
                nre = (1:nn).'; % Equality constraints determine everything. 
                nr = []; % All inequality constraints are therefore redundant.             
                return
            end
        end

    end  
    
    if ~is_inequality_constrained
        error('No inequality constraints detected. (Consider box constraints on variables.)');
    end

    if is_equality_constrained
        % If there are equality constraints, then we modify the inequality constraints to be constraints on the null space of A_eq 
        AAA = A * Neq;
        bbb = b - A*x0;
    else % No equality constraints.
        AAA = A;
        bbb = b;
    end

    null_space_dim = size(AAA, 2);
  
    if null_space_dim == 1 % Special case
        
        idx_ub = sign(AAA) ==  1;
        idx_lb = sign(AAA) == -1;
        idx_0  = sign(AAA) ==  0;

        Q = bbb./AAA;
        U = Q; 
        U(~idx_ub) = inf;
        L = Q;
        L(~idx_lb) = -inf;
        
        [ub, uloc] = min(U);
        [lb, lloc] = max(L);
        
        if ~all(bbb(idx_0)>= 0) || ub < lb % infeasible
            
            V = []; nr = []; nre = [];
            return
            
        elseif ~isfinite(ub) || ~isfinite(lb)
            error('Non-bounding constraints detected along 1-dimension. (Consider box constraints on variables.)');
        end
        
        Zt = [lb;ub];
        
        if nargout > 1
            nr = unique([lloc, uloc]); 
            nr = nr(:);
        end
      
    else    
        % ╭───────────────────────────────────────╮
        % │             Call con2vert             │
        % ╰───────────────────────────────────────╯
        try
            if nargout > 1
                [Zt, nr] = con2vert(AAA, bbb, TOL, checkbounds);
            else
                Zt = con2vert(AAA, bbb, TOL, checkbounds); 
            end
        catch caught_err
            err = pwintz.Exception("lcon2vert:con2vert", "lcon2vert(A, b, Aeq, beq, TOL=%s, checkbounds=%s) failed due to an error in con2vert(AAA, bbb, TOL, checkbounds) with A=%D\nb'=%.2g\nAeq=%D\nbeq'=%.4g\n\nAAA=%D\nbbb'=%.4g", TOL,checkbounds, A, b, Aeq, beq, AAA, bbb');
            caught_err = caught_err.addCause(err);
            rethrow(caught_err);
        end
    end
        
    if is_equality_constrained && ~isempty(Zt)
        V = bsxfun(@plus, Zt*Neq.', x0(:).'); 
    else
        V = Zt;
    end

    if isempty(V)
        nr = []; nre = []; 
    end
  
end

function [V, nr] = con2vert(A, b, TOL, checkbounds)
% CON2VERT - convert a convex set of constraint inequalities into the set
%            of vertices at the intersections of those inequalities;i.e.,
%            solve the "vertex enumeration" problem. Additionally,
%            identify redundant entries in the list of inequalities.
% 
% V = con2vert(A, b)
% [V, nr] = con2vert(A, b)
% 
% Converts the polytope (convex polygon, polyhedron, etc.) defined by the
% system of inequalities A*x <= b into a list of vertices V. Each ROW
% of V is a vertex. For n variables:
% A = m x n matrix, where m >= n (m constraints, n variables)
% b = m x 1 vector (m constraints)
% V = p x n matrix (p vertices, n variables)
% nr = list of the rows in A which are NOT redundant constraints
% 
% NOTES: (1) This program employs a primal-dual polytope method.
%        (2) In dimensions higher than 2, redundant vertices can
%            appear using this method. This program detects redundancies
%            at up to 6 digits of precision, then returns the
%            unique vertices.
%        (3) Non-bounding constraints give erroneous results; therefore,
%            the program detects non-bounding constraints and returns
%            an error. You may wish to implement large "box" constraints
%            on your variables if you need to induce bounding. For example,
%            if x is a person's height in feet, the box constraint
%            -1 <= x <= 1000 would be a reasonable choice to induce
%            boundedness, since no possible solution for x would be
%            prohibited by the bounding box.
%        (4) This program requires that the feasible region have some
%            finite extent in all dimensions. For example, the feasible
%            region cannot be a line segment in 2-D space, or a plane
%            in 3-D space.
%        (5) At least two dimensions are required.
%        (6) See companion function VERT2CON.
%        (7) ver 1.0: initial version, June 2005
%        (8) ver 1.1: enhanced redundancy checks, July 2005
%        (9) Written by Michael Kleder
%
% Modified by Matt Jacobson - March 30, 2011

    %%% 3/4/2012 Improved boundedness test - unfortunately slower than Michael Kleder's
    if checkbounds
        
        % Check if the constraints given an unbounded set by treating all of the rows in A as vertices of a polytope. 
        % If the inequality constraints for that polytope has a negative RHS, then 
        [~, bb, ~, bbeq] = vert2lcon(A, TOL);
        
        if any(bb <= 0) || ~isempty(bbeq)
            error('Non-bounding constraints detected. (Consider box constraints on variables.)');
        end
        
        clear bb bbeq;
        
    end
    
    dim = size(A, 2);
    
    %%% Matt J initialization
    if strictinpoly(b, TOL)  
        c = zeros(dim, 1);
    else
        slackfun = @(c) b - A*c;

        % Initializer0
        % Use the pseudoinverse A to find the least squares solution to A*x = b.
        c = pinv(A)*b; % 02/17/2012 -replaced with pinv()
        slack = slackfun(c);

        if ~approxinpoly(slack, TOL) % Initializer1
            c = Initializer1(TOL, A, b, c);
            slack = slackfun(c);
        end

        if  ~approxinpoly(slack, TOL)  % Attempt refinement
            % disp('It is unusually difficult to find an interior point of your polytope. This may take some time... ');

            c = Initializer2(TOL, A, b, c);
            %[c, fval] = Initializer1(TOL, A, b, c, 10000);
            slack = slackfun(c);
        end

        if ~approxinpoly(slack, TOL)
            % error('Unable to locate a point near the interior of the feasible region.')
            V = [];
            nr = [];
            return
        end

        if ~strictinpoly(slack, TOL) % Added 02/17/2012 to handle initializers too close to polytope surface

            % Find the indices in the slack variable where slack approximately equals zero, indicating that there is an exact solution to Ax = b for that row.
            % * Changed 9/11/20205 to use the max(abs(slack)) instead of max(slack), to get the right relative tolerance in the case where the largest entry is negative. 
            abs_tolerance = max(abs(slack))*TOL;
            is_slack_zero = (abs(slack) <= abs_tolerance);

            Amod = A; 
            bmod = b; 

            % For each inequality constraint where the slack is essentially zero, they are added as equality constraints.
            Amod(is_slack_zero,:) = []; 
            bmod(is_slack_zero)   = [];

            Aeq = A(is_slack_zero,:); % pick the nearest face to c
            beq = b(is_slack_zero);

            % A_ineq_face = A(~is_slack_zero, :);
            % b_ineq_face = b(~is_slack_zero);
            % Aeq_face = [Aeq; A(~is_slack_zero, :)];
            % beq_face = [beq; b(~is_slack_zero)];
            % faceVertices = polyhedron.lcon2vert(A_ineq_face, b_ineq_face, Aeq_face, beq_face, TOL, true);

            faceVertices = polyhedron.lcon2vert(Amod, bmod, Aeq, beq, TOL, true);
            if isempty(faceVertices)
                msg = pwintz.strings.format('Something''s wrong. Couldn''t find face vertices with relative tolerance %.2g (abs_tolerance = %.2g). Possibly polyhedron is unbounded.\nAmod = %D,\nbmod = %D\nis_slack_zero = %d.', TOL, abs_tolerance, Amod, bmod, is_slack_zero);
                error("lcon2vert:FACE_VERTS_NOT_FOUND", msg);
            end


            % Take any vertex - find local recession cone vector
            c     = faceVertices(1,:).'; 
            slack = slackfun(c);

            abs_tolerance = max(abs(slack))*TOL;
            is_slack_zero = (abs(slack) <= abs_tolerance);

            Asub = A(is_slack_zero,:); 
            bsub = b(is_slack_zero,:);

            [aa, bb, aaeq, bbeq] = vert2lcon(Asub);
            aa = [aa; aaeq; -aaeq];
            bb = [bb; bbeq; -bbeq];

            clear aaeq bbeq;

            [bmin, idx] = min(bb);

            if bmin >= -TOL
                warning('Something''s wrong. We should have found a recession vector (bb < 0).');
            end      

            Aeq2 = null(aa(idx,:)).';
            beq2 = Aeq2*c; % find intersection of polytope with line through facet centroid.

            linetips = polyhedron.lcon2vert(A, b, Aeq2, beq2, TOL, 1);

            if isempty(linetips) 
                error("Failed to identify line segment through interior for A=%s, b=%s, Aeq2=%s, beq2=%s.", mat2str(A), mat2str(b), mat2str(Aeq2), mat2str(beq2));
            elseif size(linetips, 1) < 2
                warning('Failed to identify line segment through interior.');
                warning('Possibly {x: Aeq*x = beq} has weak intersection with interior({x: Ax <= b}).');
            end
            pwintz.assertions.assertAllFinite(linetips, name="linetips");

            lineCentroid = mean(linetips);% Relies on boundedness
            clear aa bb;

            c = lineCentroid(:);
            slack = slackfun(c);

            pwintz.assertions.assertAllFinite(lineCentroid);
            pwintz.assertions.assertAllFinite(c);
            pwintz.assertions.assertAllFinite(slack);
        end

        b = slack;
        pwintz.assertions.assertNoneEqual(slack, 0, "Some of the entries of slack are zero:\nA=%D\nb=%D", A, b)
    end
    %%% end Matt J initialization
    
    pwintz.assertions.assertNoneEqual(b, 0, "Some of the entries of b are zero:\nA=%D\nb=%D", A, b)
    
    D = bsxfun(@rdivide, A, b); 
    
    pwintz.assertions.assertAll(isfinite(D), "Some of the entries of D where not finite: %D\nA=%D\nb=%D", D, A, b)

    k = convhulln(D);
    nr = unique(k(:));
    
    G  = zeros(size(k, 1), dim);
    ee = ones(size(k, 2), 1);
    discard = false( 1, size(k, 1) );
    
    for ix = 1:size(k, 1) % 02/17/2012 - modified
        
        F = D(k(ix,:),:);
        if lindep(F, TOL)< dim
            discard(ix) = 1;
            continue; 
        end

        G(ix,:) = F\ee;
        
    end
    
    G(discard,:) = [];
    
    V = bsxfun(@plus, G, c.'); 
    
    [discard, I] = unique(round(V*1e6), 'rows');
    V = V(I,:);
    
return


end

function [c, fval] = Initializer1(TOL, A, b, c, maxIter)
       
    thresh = -10*max(eps(b));
    
    if nargin > 4
        [c, fval] = fminsearch(@(x) max([thresh; A*x-b]), c, optimset('MaxIter', maxIter));
    else
        [c, fval] = fminsearch(@(x) max([thresh; A*x-b]), c); 
    end
    
end

function c = Initializer2(TOL, A, b, c)
    
    maxIter = 100000;
 
    [mm, nn] = size(A);
    
    Ap = pinv(A);        
    Aaug = speye(mm)-A*Ap;
    Aaugt = Aaug.';
    
    M = Aaugt*Aaug;
    C = sum(abs(M), 2);
    C(C <= 0) = min(C(C > 0));
    
    slack = b-A*c;
    slack(slack < 0) = 0;
     
    %     relto = norm(b);
    %     relto = relto + (relto == 0); 
    %     
    %      relres = norm(A*c-b)/relto;

     
    IterThresh = maxIter; 
    s = slack; 
    ii = 0;
    % for ii = 1:maxIter
    while ii <= 2*maxIter % HARDCODE
        
       ii = ii+1; 
       if ii > IterThresh
           % warning 'This is taking a lot of iterations'
           IterThresh = IterThresh+maxIter;
       end          

        s = s-Aaugt*(Aaug*(s-b))./C;   
        s(s< 0) = 0;

        c = Ap*(b-s);
        % slack = b-A*c;
        % relres = norm(slack)/relto;
        % if all(0 < slack, 1)||relres < 1e-6||ii == maxIter, break;  end
    end
end

function [r, idx, Xsub] = lindep(X, tol)
% Extract a linearly independent set of columns of a given matrix X
%
%    [r, idx, Xsub] = lindep(X)
%
% in:
%
%  X: The given input matrix
%  tol: A rank estimation tolerance. Default = 1e-10
%
% out:
%
% r: rank estimate
% idx:  Indices (into X) of linearly independent columns
% Xsub: Extracted linearly independent columns of X

    if ~nnz(X) % X has no non-zeros and hence no independent columns
        
        Xsub = []; 
        idx  = [];
        return
    end

    if nargin < 2
        tol = 1e-10;
    end
    [Q, R, E] = qr(X, 0); 
    
    diagr = abs(diag(R));

    % Rank estimation
    r = find(diagr >= tol*diagr(1), 1, 'last'); % rank estimation

    if nargout > 1
        idx = sort(E(1:r));
        idx = idx(:);
    end

    
    if nargout > 2
        Xsub = X(:, idx);                      
    end    
end                 

     
function [A, b] = rownormalize(A, b)
    % Modifies A, b data pair so that norm of rows of A is either 0 or 1
 
    if isempty(A)
        return; 
    end

    assert(size(A, 1) == size(b, 1), "rownormalize(): The size of A and b must match (before normalization).");
 
    normsA = sqrt(sum(A.^2, 2));
    idx = normsA > 0;
    A(idx,:) = bsxfun(@rdivide, A(idx,:), normsA(idx));
    b(idx) = b(idx)./normsA(idx);       

    assert(size(A, 1) == size(b, 1), "rownormalize(): The size of A and b must match after normalization.");

end

function tf = approxinpoly(s, TOL)
    smax = max(s);

    if smax <= 0
        tf = false; 
        return 
    end

    tf = all(s >= -smax*TOL);

end

function tf = strictinpoly(s, TOL)
        
    smax = max(s);

    if smax <= 0
        tf = false; 
        return 
    end

    tf = all(s >= smax*TOL);
end
     
         
         
         
     