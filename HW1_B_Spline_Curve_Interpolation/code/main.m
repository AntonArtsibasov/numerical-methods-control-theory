function main()

% Функции для задания точек соответствующих кривых
circle = @(k) [cos((0:k-1)'./(k-1).*2*pi), sin((0:k-1)'./(k-1).*2*pi)];
cardioid = @(k) [2*cos((0:k-1)'./(k-1).*2*pi) - cos((0:k-1)'./(k-1).*4*pi), 2*sin((0:k-1)'./(k-1).*2*pi) - sin((0:k-1)'./(k-1).*4*pi)];
astroid = @(k) [cos((0:k-1)'./(k-1).*2*pi).^3, sin((0:k-1)'./(k-1).*2*pi).^3];
spiral = @(k) [(0:k-1)'.*cos((0:k-1)'./(k-1).*2*pi)./k-1, (0:k-1)'.*sin((0:k-1)'./(k-1).*2*pi)./k-1];

% Выбор кривой
filename = 'var1_z2.dat';
%S = load(filename);
S = cardioid(40);


% Находим количество точек
m = length(S);


% Находим сам интерполянт
int_func = B_spline_interpolation(S);

% Задаем массив аргументов
T = linspace(0,m-1, 1000)';

% Выводим на экран
K = int_func(T);
hold on
grid on
plot(K(:,1), K(:,2))

for i=1:m
    plot(S(i,1), S(i,2), 'r*')
end

xlabel('X');
ylabel('Y');
title('Кривая')
set(gcf, 'color', 'white');
set(gcf, 'Position', [700 150 800 700]);
hold off
end




% Функция для вызова одного базисного сплайна по заданным узлам
function func = B_spline(nods)
n = length(nods);
B_slp_cell = cell(n/2*(n-1), 1);
for i=2:n-2
    B_slp_cell{i} = @(t) heaviside(t-nods(i))-heaviside(t-nods(i+1));
end
if n>=1
    B_slp_cell{1} = @(t) heaviside(t-nods(1))-heaviside(t-nods(2));
    B_slp_cell{n-1} = @(t) heaviside(t-nods(n-1))-heaviside(t-nods(n));
end
k = 0;
for i=1:n-2
    for j=1:n-1-i
        if (nods(j+i) == nods(j))
            if (nods(j+i+1) == nods(j+1))
                B_slp_cell{n-1 + k + j} = @(t) 0;
            else
                B_slp_cell{n-1 + k + j} = @(t)  (nods(j+i+1) - t)./(nods(j+i+1) - nods(j+1)).*B_slp_cell{k+j+i}(t);
            end
        elseif (nods(j+i+1) == nods(j+1))
            B_slp_cell{n-1 + k + j} = @(t)  (t - nods(j))./(nods(j+i) - nods(j)).*B_slp_cell{k+j+i-1}(t);
        else
            B_slp_cell{n-1 + k + j} = @(t)  (t - nods(j))./(nods(j+i) - nods(j)).*B_slp_cell{k+j+i-1}(t) + (nods(j+i+1) - t)./(nods(j+i+1) - nods(j+1)).*B_slp_cell{k+j+i}(t);
        end
    end
    k = k + n-1-i;
end
func = @(t) B_slp_cell{n/2*(n-1)}(t);
end




% Получение интерполянта
function func = B_spline_interpolation(S)
m = length(S);
T_arr = -3:1:m+2;

A = zeros(m+2);


B_spl = cell(m+2,1);
for i=1:m+2
    B_spl{i} = B_spline(T_arr(i:i+4));
end

for i=2:m+1
    for j=max(1,i-1):1:min(m+2,i+1)
        A(i,j) = B_spl{j}(i-2);
    end
end

% Задаем условия равенства нулю значений производных на концах отрезка
A(1,1) = (B_spl{1}(0.001)-B_spl{1}(-0.001))/0.002;
A(1,2) = (B_spl{2}(0.001)-B_spl{2}(-0.001))/0.002;
A(1,3) = (B_spl{3}(0.001)-B_spl{3}(-0.001))/0.002;
A(m+2,m) = (B_spl{m}(m-1+0.001)-B_spl{m}(m-1-0.001))/0.002;
A(m+2,m+1) = (B_spl{m+1}(m-1+0.001)-B_spl{m+1}(m-1-0.001))/0.002;
A(m+2,m+2) = (B_spl{m+2}(m-1+0.001)-B_spl{m+2}(m-1-0.001))/0.002;

B1 = linsolve(A, [0; S(:,1); 0]);
B2 = linsolve(A, [0; S(:,2); 0]);

    function sum = spl(t) 
        P = length(t);
        sum = zeros(P,2);
        for d=1:P
            for l=max(0,floor(t(d))-3):1:min(m+1,floor(t(d))+4)
                sum(d,1) = sum(d,1) + B1(l+1)*B_spl{l+1}(t(d));
                sum(d,2) = sum(d,2) + B2(l+1)*B_spl{l+1}(t(d));             
            end
        end
    end

func = @(t) spl(t);
end