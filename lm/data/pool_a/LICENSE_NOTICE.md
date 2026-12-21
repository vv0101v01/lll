# License Overview / 授權總說明

本倉庫包含「程式工具」與「多授權語料文本」。**語料文本不適用單一 MIT 授權覆蓋**，各部分的授權權利歸屬如下：

| 路徑 | 授權（License） | 說明 |
|---|---|---|
| `sets/*/`、`themes/*/` 裡的 **Public Domain** `.txt` | **Public Domain**（bibrec 標示 `Public domain in the USA.`） | Project Gutenberg 公版書；各檔來源與 bibrec URL 見各資料夾 `ATTRIBUTIONS.md` |
| `sets/*/`、`themes/*/` 裡的 **CC BY 3.0** `.txt` | **CC BY 3.0** — <https://creativecommons.org/licenses/by/3.0/> | Open High School of Utah（`https://courses.oermn.org` 課程 93／94／95，English 10B、9B、9A）課程教學頁 |
| `sets/*/`、`themes/*/` 裡的 **CC BY 4.0** `.txt` | **CC BY 4.0** — <https://creativecommons.org/licenses/by/4.0/> | Lumen Learning 及該頁標示的章節作者，經 QuillBot 課程頁託管（逐頁核實 `by/4.0`，非 `by-sa/4.0`、非 `by-nc-sa/4.0`、非 `by-nc-nd/4.0`） |
| `extras_not_in_pool_a/baseline_pd_reference_NOT_IN_POOL_A.zip` 內的文本 | **Public Domain**（Darwin #1228、Huygens #14725，bibrec 標示 `Public domain in the USA.`） | **刻意排除於 Pool A 之外**的基準對照文本（`pool_a_eligible: false`） |
| `extras_not_in_pool_a/by_sa_optional_CC_BY-SA_4.0_pool_a_eligible_FALSE.zip` 內的文本 | **CC BY-SA 4.0** — <https://creativecommons.org/licenses/by-sa/4.0/> | **絕非 Pool A**（`pool_a_eligible: false`）！含 ShareAlike（相同方式分享）條款；解壓、分享或改編須遵守 CC BY-SA 4.0（詳見壓縮檔內 `CC_BY_SA_4.0_LICENSE_NOTICE.md` 與逐篇 `revid` 永久連結）。 |
| 本倉庫自寫的小工具（`loader.py`、`tools/build_packs.py`） | **MIT License** | 方便任何專案自由複製、修改、內嵌到自己的專案裡 |

MIT License (for the helper scripts `loader.py` and `tools/build_packs.py` only):
Permission is hereby granted, free of charge, to any person obtaining a copy of this software to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions: The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software. THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND.

**CC BY 3.0 / CC BY 4.0 使用者請注意**：如果您要公開再散布或基於這些文本再發布衍生版本，請依照 `CC BY` 條款：保留署名（Attribution，見各資料夾 `ATTRIBUTIONS.md`）、附上授權連結、標明做了修改（原始文本經過去除頁眉頁尾、HTML／格式標籤、轉檔者註記、頁碼與非正文段落清洗並合輯）。原創者並未背書本彙編。
