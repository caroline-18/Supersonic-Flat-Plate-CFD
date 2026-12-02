function D = fdDerivative(A,h,dimension,direction)
%FDDERIVATIVE First derivative on a uniform Cartesian grid.
% dimension = 1 for x and 2 for y. Central boundary derivatives use
% second-order one-sided formulas; forward/backward boundary closures are
% first order.

if h <= 0
    error('Grid spacing must be positive.');
end
if dimension ~= 1 && dimension ~= 2
    error('dimension must be 1 (x) or 2 (y).');
end

D = zeros(size(A));
n = size(A,dimension);
if n < 3
    error('At least three points are required in each differentiated direction.');
end

switch lower(direction)
    case 'forward'
        if dimension == 1
            D(1:n-1,:) = (A(2:n,:)-A(1:n-1,:))./h;
            D(n,:) = (A(n,:)-A(n-1,:))./h;
        else
            D(:,1:n-1) = (A(:,2:n)-A(:,1:n-1))./h;
            D(:,n) = (A(:,n)-A(:,n-1))./h;
        end

    case 'backward'
        if dimension == 1
            D(2:n,:) = (A(2:n,:)-A(1:n-1,:))./h;
            D(1,:) = (A(2,:)-A(1,:))./h;
        else
            D(:,2:n) = (A(:,2:n)-A(:,1:n-1))./h;
            D(:,1) = (A(:,2)-A(:,1))./h;
        end

    case 'central'
        if dimension == 1
            D(2:n-1,:) = (A(3:n,:)-A(1:n-2,:))./(2.0*h);
            D(1,:) = (-3.0*A(1,:)+4.0*A(2,:)-A(3,:))./(2.0*h);
            D(n,:) = (3.0*A(n,:)-4.0*A(n-1,:)+A(n-2,:))./(2.0*h);
        else
            D(:,2:n-1) = (A(:,3:n)-A(:,1:n-2))./(2.0*h);
            D(:,1) = (-3.0*A(:,1)+4.0*A(:,2)-A(:,3))./(2.0*h);
            D(:,n) = (3.0*A(:,n)-4.0*A(:,n-1)+A(:,n-2))./(2.0*h);
        end

    otherwise
        error('direction must be forward, backward or central.');
end
end

