# Dünya köşesi

- `ulkeler.json`: Natural Earth 1:50m ülke sınırları (kamu malı), sadeleştirilmiş TopoJSON. `k`: ülke kodu, `n`: Türkçe ad.
- `dunya3b.src.js`: 3B kürenin kaynağı. `dunya3b.js`: tarayıcıya giden derlenmiş hâli.
- Derleme: `npm i d3-geo topojson-client esbuild && npx esbuild dunya3b.src.js --bundle --minify --format=iife --charset=utf8 --outfile=dunya3b.js`
- Kullanılan kütüphaneler: d3-geo, topojson-client (ISC lisansı).
- Ay ve Güneş'in yeri tarayıcının saatiyle hesaplanır (Meeus serileri, `gelgit.py` ile aynı). Uzaklık ve boy ölçekli değildir.
