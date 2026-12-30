function txt=jpke_R3_format_number(x)
% Display only: ~three decimals, no gratuitous trailing zeros.
if ~isfinite(x),txt='--';return;end
if x==0,txt='0';return;end
if abs(x)<1e-3
    power=floor(log10(abs(x)));
    mant=x/(10^power);
    txt=sprintf('%.3g\\times 10^{%d}',mant,power);
else
    txt=sprintf('%.3f',x);
    txt=regexprep(txt,'0+$','');
    txt=regexprep(txt,'\.$','');
end
end
