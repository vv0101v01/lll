# 日常問答與 How-To 實作手冊 / Q&A and How-To Handbooks（`themes/03_qa_and_howto_handbooks/`）

問答百科（A Catechism of Familiar Things、The Reason Why）與 how-to 手冊（Enquire Within、Boy Scouts Handbook、Inventing for Boys），富含問答句型、祈使句與步驟說明。

- 內含 **`5` 個乾淨 `.txt` 檔**（放在此資料夾最上層），合計 **`600,481`** 個英文字母詞元、**`3,410,107` bytes**（約 `3.25 MB`）。
- 來源文件數：**5** 篇；授權組成（依來源檔計）：`{"Public Domain": 5}`。
- 全部只屬於授權白名單：`Public Domain` / `CC BY 3.0` / `CC BY 4.0`（`pool_a_eligible: true`）。**保留大小寫、無 `<unk>`、無 PG 版權頁**。

## 怎麼直接拿去用

```python
import glob
files = sorted(glob.glob('themes/03_qa_and_howto_handbooks/*.txt'))  # 只會抓到乾淨正文 .txt，說明檔都是 .md/.json
texts = [open(f, encoding='utf-8').read() for f in files]
```

或 Hugging Face datasets：`load_dataset('text', data_files='themes/03_qa_and_howto_handbooks/*.txt')`。

## 去重提醒（重要）
`themes/` 底下的 7 個主題資料夾設計成**兩兩互不重疊**（101 篇 Pool A 來源各自剛好歸屬 1 個主題）。因此您可以：
- **單獨拿某一個主題**去用；或
- **把 `themes/` 底下所有主題一起用**（`glob('themes/*/*.txt')`），這樣會得到**恰好一份完整 Pool A（101 篇、6,324,275 詞，每篇只出現一次）**，絕不重複！
但是請不要把 `themes/` 又拿去跟 `sets/full_*`、`sets/primary_*` 等全量／學段包疊加，因為它們是同一批 Pool A 文章。

完整出處、子頁連結與授權聲明請看本資料夾的 `ATTRIBUTIONS.md` 與 `manifest.json`。
