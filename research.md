---
layout: default
---

## Topics I have enjoyed working on

<div class="research">
{% for group in site.data.research %}
<h3>{{ group.topic }}</h3>
{% include entries.html entries=group.entries %}
{% endfor %}
</div>
