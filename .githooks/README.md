# Git hooks

`pre-commit` 在提交前執行 `moon check --deny-warn`，與 CI 的第一關相同。

啟用：

```bash
git config core.hooksPath .githooks
```
